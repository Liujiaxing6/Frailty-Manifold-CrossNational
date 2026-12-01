# ==============================================================================
# Script 03: All-Cause Mortality Prognosis, Fair Comparator Benchmarking,
#            Frozen-Coefficient External Calibration & Continuous RCS Analysis
#
# Inputs (from Scripts 01 & 02):
#   - ./results/01_harmonization/Stage0_Ready_For_DDRTree.RData
#   - ./results/01_harmonization/Stage0_Baseline_and_Longitudinal_Matrix.RData
#   - ./results/01_harmonization/Stage0_Revision_Assets.RData
#   - ./results/02_manifold_topology/Stage1_DDRTree_and_Projections.RData
#   - ./results/02_manifold_topology/Phase2_Independent_Topology_Assets.RData
#
# Outputs (written to ./results/03_mortality_prognosis/):
#   - Phase3A_1_Prognosis_Assets.RData
#   - CSV summary tables & publication-grade PDF figures
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(survival)
  library(ranger)
  library(glmnet)
  library(timeROC)
  library(survIDINRI)
  library(broom)
  library(patchwork)
  library(meta)
  library(rms)
  library(parallel)
  library(haven)
  library(scales)
  library(mice)
})

dir_01  <- file.path("results", "01_harmonization")
dir_02  <- file.path("results", "02_manifold_topology")
out_dir <- file.path("results", "03_mortality_prognosis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Execution parameters (adjust downward only for quick dry-run testing)
N_BOOT_MAIN <- 500
N_BOOT_BIG  <- 200
N_PERT_IDI  <- 200
N_CORES     <- max(1L, min(detectCores() - 1L, 6L))

pub_state_colors <- c("State 1" = "#332288", "State 2" = "#44AA99",
                      "State 3" = "#C99700", "State 4" = "#CC3311")

core_features <- c(
  "lgrip", "rgrip", "dressa", "batha", "eata", "beda", "toilta",
  "medsa", "moneya", "shopa", "mealsa", "chaira", "climsa",
  "lifta", "stoopa", "armsa", "dimea", "imrc", "dlrc"
)
reverse_vars <- c("lgrip", "rgrip", "imrc", "dlrc")
zap_num      <- function(x) suppressWarnings(as.numeric(haven::zap_labels(x)))

cat("[Script 03] Loading upstream assets from Scripts 01 and 02...\n")
load(file.path(dir_01, "Stage0_Ready_For_DDRTree.RData"))
load(file.path(dir_01, "Stage0_Baseline_and_Longitudinal_Matrix.RData"))
load(file.path(dir_01, "Stage0_Revision_Assets.RData"))
load(file.path(dir_02, "Stage1_DDRTree_and_Projections.RData"))
load(file.path(dir_02, "Phase2_Independent_Topology_Assets.RData"))

# ------------------------------------------------------------------------------
# Helper Functions: SMD, Weighted Breslow H0(t), Step KM & Risk Table
# ------------------------------------------------------------------------------
calc_smd <- function(x1, x0, w1 = NULL, w0 = NULL, is_bin = FALSE) {
  ok1 <- !is.na(x1); ok0 <- !is.na(x0)
  if (!is.null(w1)) ok1 <- ok1 & !is.na(w1)
  if (!is.null(w0)) ok0 <- ok0 & !is.na(w0)
  x1 <- x1[ok1]; x0 <- x0[ok0]
  w1 <- if (is.null(w1)) rep(1, length(x1)) else w1[ok1]
  w0 <- if (is.null(w0)) rep(1, length(x0)) else w0[ok0]
  m1 <- weighted.mean(x1, w1); m0 <- weighted.mean(x0, w0)
  denom <- if (is_bin) {
    sqrt((m1 * (1 - m1) + m0 * (1 - m0)) / 2)
  } else {
    sqrt((sum(w1 * (x1 - m1)^2) / sum(w1) + sum(w0 * (x0 - m0)^2) / sum(w0)) / 2)
  }
  if (is.na(denom) || denom == 0) return(0)
  abs(m1 - m0) / denom
}

calc_breslow_h0 <- function(time, status, lp, w, t_eval = 5.0) {
  ord <- order(time)
  t_s <- time[ord]; d_s <- status[ord]; w_s <- w[ord]
  risk_sum <- rev(cumsum(rev(exp(lp[ord]) * w_s)))
  ev_idx   <- which(d_s == 1 & t_s <= t_eval)
  if (length(ev_idx) == 0) return(0)
  sum(w_s[ev_idx] / risk_sum[match(t_s[ev_idx], t_s)])
}

make_step_ribbon_df <- function(df_one) {
  n <- nrow(df_one)
  if (n <= 1) return(df_one)
  y_idx <- rep(seq_len(n), each = 2)[-(2 * n)]
  t_idx <- c(1L, rep(2:n, each = 2))
  out   <- df_one[y_idx, , drop = FALSE]
  out$time <- df_one$time[t_idx]
  out
}

prep_km_step_data <- function(df, max_t) {
  df$State_Label <- factor(paste0("State ", df$State), levels = names(pub_state_colors))
  fit_km <- survfit(Surv(true_followup_years, death_status) ~ State_Label, data = df, weights = ipw_weight)
  km_raw <- broom::tidy(fit_km)
  if (!("strata" %in% colnames(km_raw))) {
    km_raw$strata <- paste0("State_Label=", as.character(unique(df$State_Label)[1]))
  }
  km_raw <- km_raw %>%
    mutate(
      State_Label = factor(gsub("^State_Label=", "", strata), levels = names(pub_state_colors)),
      conf.low    = ifelse(is.na(conf.low),  estimate, pmax(0, conf.low)),
      conf.high   = ifelse(is.na(conf.high), estimate, pmin(1, conf.high))
    ) %>%
    filter(time <= max_t)
  
  bind_rows(lapply(unique(km_raw$State_Label), function(st) {
    sub_s <- km_raw %>% filter(State_Label == st) %>% arrange(time)
    start_row <- data.frame(time = 0, estimate = 1, conf.low = 1, conf.high = 1,
                            State_Label = factor(st, levels = names(pub_state_colors)))
    sub_s <- bind_rows(start_row, sub_s %>% dplyr::select(time, estimate, conf.low, conf.high, State_Label))
    last_row <- tail(sub_s, 1)
    if (last_row$time < max_t) {
      end_row <- last_row; end_row$time <- max_t
      sub_s <- bind_rows(sub_s, end_row)
    }
    make_step_ribbon_df(sub_s)
  }))
}

build_risk_table_plot <- function(df, t_breaks, max_t, show_y_labels = TRUE) {
  df$State_Label <- factor(paste0("State ", df$State), levels = names(pub_state_colors))
  rt_rows <- expand.grid(State_Label = names(pub_state_colors), time = t_breaks, stringsAsFactors = FALSE)
  rt_rows$n_risk <- mapply(function(st, tt) sum(df$State_Label == st & df$true_followup_years >= tt, na.rm = TRUE),
                           rt_rows$State_Label, rt_rows$time)
  rt_rows$State_Label <- factor(rt_rows$State_Label, levels = rev(names(pub_state_colors)))
  
  p_rt <- ggplot(rt_rows, aes(x = time, y = State_Label, label = format(n_risk, big.mark = ","), color = State_Label)) +
    geom_text(size = 3.0, fontface = "bold", show.legend = FALSE) +
    scale_color_manual(values = pub_state_colors) +
    scale_x_continuous(limits = c(-max_t * 0.05, max_t * 1.05), breaks = t_breaks) +
    theme_minimal(base_size = 10) +
    labs(x = NULL, y = NULL, title = if (show_y_labels) "Number at risk (unweighted)" else " ") +
    theme(
      plot.title  = element_text(size = 9.5, face = "bold", hjust = 0, color = "#333333"),
      panel.grid  = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = if (show_y_labels) element_text(face = "bold", size = 9, color = "black") else element_blank(),
      axis.ticks  = element_blank(),
      plot.margin = margin(t = 2, r = 10, b = 4, l = if (show_y_labels) 6 else 4)
    )
  list(plot = p_rt, data = rt_rows)
}

# ------------------------------------------------------------------------------
# 1. Lock SHARE Derivation Coordinates & Frozen PCA+Kmeans Comparator
# ------------------------------------------------------------------------------
cat("  [1/6] Locking aligned SHARE derivation manifold and frozen PCA+Kmeans...\n")

deriv_topo <- as.data.frame(heatmap_data) %>%
  mutate(
    Subject_ID = gsub("\\..*$", "", as.character(Subject_ID)),
    State      = factor(as.character(State), levels = c("1", "2", "3", "4")),
    dim1       = as.numeric(dim1),
    dim2       = as.numeric(dim2),
    Pseudotime = as.numeric(Pseudotime)
  ) %>%
  distinct(Subject_ID, .keep_all = TRUE)

for (col in core_features) deriv_topo[[col]] <- as.numeric(deriv_topo[[col]])
pt_min_global <- min(deriv_topo$Pseudotime, na.rm = TRUE)
pt_max_global <- max(deriv_topo$Pseudotime, na.rm = TRUE)
deriv_ids     <- unique(deriv_topo$Subject_ID)

b_sh_dedup <- deriv_topo$dressa + deriv_topo$batha + deriv_topo$chaira - deriv_topo$lgrip - deriv_topo$rgrip
pca_sh_fit <- prcomp(deriv_topo[, core_features], center = TRUE, scale. = TRUE)
set.seed(2026)
km_sh_fit  <- kmeans(pca_sh_fit$x[, 1:2], centers = 4, nstart = 50, iter.max = 100)
km_ord     <- data.frame(cl = km_sh_fit$cluster, b = b_sh_dedup) %>%
  group_by(cl) %>% summarise(mb = mean(b, na.rm = TRUE), .groups = "drop") %>% arrange(mb)
km_centers_sh <- km_sh_fit$centers[km_ord$cl, , drop = FALSE]

project_pca_km <- function(df) {
  mat <- as.matrix(df[, core_features]); storage.mode(mat) <- "numeric"
  pcs <- predict(pca_sh_fit, newdata = mat)[, 1:2, drop = FALSE]
  dists <- sapply(1:4, function(k) (pcs[, 1] - km_centers_sh[k, 1])^2 + (pcs[, 2] - km_centers_sh[k, 2])^2)
  data.frame(
    PC1 = pcs[, 1], PC2 = pcs[, 2],
    Kmeans_Cluster = relevel(factor(apply(dists, 1, which.min), levels = c("1", "2", "3", "4")), ref = "1")
  )
}

# ------------------------------------------------------------------------------
# 2. SHARE Single-Wave Alive Audit (n = 42,535) & Joint IPW Sensitivity
# ------------------------------------------------------------------------------
cat("  [2/6] Auditing SHARE single-wave alive sample and joint IPW sensitivity...\n")

share_all_tmp <- as.data.frame(share_ready) %>%
  mutate(Subject_ID = as.character(mergeid)) %>%
  dplyr::select(-any_of(c("State", "Pseudotime", "dim1", "dim2")))
for (col in core_features) share_all_tmp[[col]] <- as.numeric(share_all_tmp[[col]])

sh_iv_df <- share_all_tmp %>% filter(!(Subject_ID %in% deriv_ids))
sh_state_all <- bind_rows(
  deriv_topo %>% dplyr::select(Subject_ID, State),
  data.frame(Subject_ID = sh_iv_df$Subject_ID,
             State = factor(predictions(predict(rf_state_sh, data = sh_iv_df)), levels = c("1", "2", "3", "4")))
)

sh_dis_base <- share_base %>%
  transmute(
    Subject_ID     = as.character(mergeid),
    base_hibpe_num = if ("base_hibpe" %in% colnames(.)) zap_num(base_hibpe) else NA_real_,
    base_diabe_num = if ("base_diabe" %in% colnames(.)) zap_num(base_diabe) else NA_real_
  ) %>%
  distinct(Subject_ID, .keep_all = TRUE)

share_audit_df <- share_all_tmp %>%
  dplyr::select(Subject_ID, ragender, raeducl, smokev, ipw_weight) %>%
  inner_join(sh_state_all, by = "Subject_ID") %>%
  inner_join(followup_meta_list$SHARE %>%
               dplyr::select(Subject_ID, base_wave, Exact_Baseline_Age, true_followup_years,
                             death_status, flag_valid_surv_time, flag_single_wave_alive, flag_death_le_base),
             by = "Subject_ID") %>%
  left_join(rockwood_fi_list$SHARE %>% dplyr::select(Subject_ID, Rockwood_FI), by = "Subject_ID") %>%
  left_join(sh_dis_base, by = "Subject_ID") %>%
  filter(!flag_death_le_base) %>%
  mutate(
    Valid_Surv  = as.integer(flag_valid_surv_time),
    Sex_Female  = ifelse(zap_num(ragender) %in% c(0, 2), 1L, 0L),
    Edu_Higher  = ifelse(!is.na(zap_num(raeducl)) & zap_num(raeducl) >= 3, 1L, 0L),
    Ever_Smoked = ifelse(!is.na(zap_num(smokev))  & zap_num(smokev)  == 1, 1L, 0L),
    Hibpe_Bin   = ifelse(!is.na(base_hibpe_num) & base_hibpe_num == 1, 1L, 0L),
    Diabe_Bin   = ifelse(!is.na(base_diabe_num) & base_diabe_num == 1, 1L, 0L),
    State       = relevel(factor(State, levels = c("1", "2", "3", "4")), ref = "1"),
    State_High  = as.integer(State %in% c("3", "4")),
    ipw_weight  = as.numeric(ifelse(is.na(ipw_weight), 1, ipw_weight))
  )

share_wave_audit <- share_audit_df %>%
  group_by(base_wave) %>%
  summarise(
    Total_N          = n(),
    Valid_Surv_N     = sum(Valid_Surv == 1),
    SingleWave_Alive = sum(flag_single_wave_alive),
    SingleWave_Pct   = round(mean(flag_single_wave_alive) * 100, 1),
    .groups = "drop"
  ) %>%
  mutate(Share_of_All_SingleWave_Pct = round(SingleWave_Alive / sum(SingleWave_Alive) * 100, 1))

share_audit_df$Age_Imp <- ifelse(is.na(share_audit_df$Exact_Baseline_Age),
                                 median(share_audit_df$Exact_Baseline_Age, na.rm = TRUE),
                                 share_audit_df$Exact_Baseline_Age)
ps_fup_fit <- glm(Valid_Surv ~ Age_Imp + Sex_Female + Edu_Higher + Ever_Smoked + Hibpe_Bin + Diabe_Bin + State,
                  data = share_audit_df, family = binomial())
p_fup_hat  <- pmin(pmax(predict(ps_fup_fit, type = "response"), 0.01), 0.99)
p_fup_marg <- mean(share_audit_df$Valid_Surv == 1)

share_audit_df <- share_audit_df %>%
  mutate(
    ipw_fup          = ifelse(Valid_Surv == 1, p_fup_marg / p_fup_hat, (1 - p_fup_marg) / (1 - p_fup_hat)),
    ipw_fup          = pmin(pmax(ipw_fup, quantile(ipw_fup, 0.01)), quantile(ipw_fup, 0.99)),
    ipw_combined_raw = ipw_weight * ipw_fup,
    ipw_combined     = pmin(pmax(ipw_combined_raw, quantile(ipw_combined_raw, 0.01)),
                            quantile(ipw_combined_raw, 0.99))
  )

d_inc <- share_audit_df %>% filter(Valid_Surv == 1)
d_exc <- share_audit_df %>% filter(flag_single_wave_alive)
smd_vars <- list(
  list(col = "Exact_Baseline_Age", label = "Baseline Age (years)",   is_bin = FALSE),
  list(col = "Sex_Female",         label = "Female (%)",             is_bin = TRUE),
  list(col = "Edu_Higher",         label = "Higher Education (%)",   is_bin = TRUE),
  list(col = "Ever_Smoked",        label = "Ever Smoked (%)",        is_bin = TRUE),
  list(col = "Hibpe_Bin",          label = "Hypertension (%)",       is_bin = TRUE),
  list(col = "Diabe_Bin",          label = "Diabetes (%)",           is_bin = TRUE),
  list(col = "Rockwood_FI",        label = "38-item Rockwood FI",    is_bin = FALSE),
  list(col = "State_High",         label = "Manifold State 3-4 (%)", is_bin = TRUE)
)

share_singlewave_smd <- bind_rows(lapply(smd_vars, function(sv) {
  v1 <- d_inc[[sv$col]]; v0 <- d_exc[[sv$col]]
  fmt <- function(v) if (sv$is_bin) sprintf("%.1f%%", mean(v, na.rm = TRUE) * 100) else sprintf("%.3f", mean(v, na.rm = TRUE))
  data.frame(
    Variable        = sv$label,
    Valid_Surv_Mean = fmt(v1),
    SingleWave_Mean = fmt(v0),
    Unweighted_SMD  = round(calc_smd(v1, v0, NULL, NULL, sv$is_bin), 4),
    FupIPW_Adj_SMD  = round(calc_smd(v1, v0, d_inc$ipw_fup, d_exc$ipw_fup, sv$is_bin), 4),
    stringsAsFactors = FALSE
  )
}))

sh_surv_sens_df <- d_inc %>% filter(!is.na(Exact_Baseline_Age), !is.na(true_followup_years), true_followup_years > 0)
f_sh_base <- Surv(true_followup_years, death_status) ~ State + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked

extract_st_hr <- function(fit, tag) {
  tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(grepl("^State", term)) %>%
    transmute(Weighting = tag, State = gsub("State", "State ", term),
              HR_95CI = sprintf("%.3f (%.3f-%.3f)", estimate, conf.low, conf.high),
              P_val   = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value)))
}

share_joint_ipw_sens <- bind_rows(
  extract_st_hr(coxph(f_sh_base, data = sh_surv_sens_df),                       "Unweighted"),
  extract_st_hr(coxph(f_sh_base, data = sh_surv_sens_df, weights = ipw_weight), "Baseline_IPW (Primary)"),
  extract_st_hr(coxph(f_sh_base, data = sh_surv_sens_df, weights = ipw_combined), "Joint_IPW (Baseline x FollowUp)")
)
sh_joint_ipw_dict <- share_audit_df %>% dplyr::select(Subject_ID, ipw_fup, ipw_combined)

# ------------------------------------------------------------------------------
# 3. Build Unified Survival Analytic Datasets & Overall/Subgroup Mortality Meta
# ------------------------------------------------------------------------------
cat("  [3/6] Building unified survival datasets, weighted KM, and 13-subgroup meta-analysis...\n")

build_master_surv <- function(ready_df, base_df, id_col, meta_df, rfi_df, cohort_label, is_share = FALSE) {
  df <- as.data.frame(ready_df) %>%
    mutate(Subject_ID = as.character(.data[[id_col]])) %>%
    dplyr::select(-any_of(c("State", "Pseudotime", "dim1", "dim2")))
  for (col in core_features) df[[col]] <- as.numeric(df[[col]])
  
  if (is_share) {
    df_d <- df %>% filter(Subject_ID %in% deriv_ids) %>%
      inner_join(deriv_topo %>% dplyr::select(Subject_ID, State, Pseudotime, dim1, dim2), by = "Subject_ID") %>%
      mutate(Is_Derivation = TRUE)
    df_iv <- df %>% filter(!(Subject_ID %in% deriv_ids)) %>%
      mutate(
        State      = factor(predictions(predict(rf_state_sh, data = .)), levels = c("1", "2", "3", "4")),
        Pseudotime = as.numeric(predictions(predict(rf_pt_sh, data = .))),
        dim1       = as.numeric(predictions(predict(rf_d1_sh, data = .))),
        dim2       = as.numeric(predictions(predict(rf_d2_sh, data = .))),
        Is_Derivation = FALSE
      )
    df <- bind_rows(df_d, df_iv)
  } else {
    df <- df %>%
      mutate(
        State      = factor(predictions(predict(rf_state_sh, data = .)), levels = c("1", "2", "3", "4")),
        Pseudotime = as.numeric(predictions(predict(rf_pt_sh, data = .))),
        dim1       = as.numeric(predictions(predict(rf_d1_sh, data = .))),
        dim2       = as.numeric(predictions(predict(rf_d2_sh, data = .))),
        Is_Derivation = FALSE
      )
  }
  
  df$Pseudotime_Norm <- pmin(pmax((df$Pseudotime - pt_min_global) / (pt_max_global - pt_min_global) * 100, 0), 100)
  df$FI_6 <- rowMeans(df[, c("dressa", "batha", "eata", "beda", "toilta", "chaira")], na.rm = TRUE)
  al19 <- df[, core_features]
  for (rv in reverse_vars) al19[[rv]] <- -1 * al19[[rv]]
  df$FI_19 <- rowMeans(al19, na.rm = TRUE)
  
  pkm <- project_pca_km(df)
  df$PC1 <- pkm$PC1; df$PC2 <- pkm$PC2; df$Kmeans_Cluster <- pkm$Kmeans_Cluster
  
  b_cov <- base_df %>%
    transmute(
      Subject_ID     = as.character(.data[[id_col]]),
      base_hibpe_num = if ("base_hibpe" %in% colnames(.)) zap_num(base_hibpe) else NA_real_,
      base_diabe_num = if ("base_diabe" %in% colnames(.)) zap_num(base_diabe) else NA_real_
    ) %>%
    distinct(Subject_ID, .keep_all = TRUE)
  
  df <- df %>%
    inner_join(meta_df %>% filter(flag_valid_surv_time) %>%
                 dplyr::select(Subject_ID, Exact_Baseline_Age, true_followup_years, death_status), by = "Subject_ID") %>%
    left_join(rfi_df %>% dplyr::select(Subject_ID, Rockwood_FI, Rockwood_FI_NoDisease), by = "Subject_ID") %>%
    left_join(b_cov, by = "Subject_ID") %>%
    mutate(
      Cohort_Name = cohort_label,
      Sex_Female  = ifelse(zap_num(ragender) %in% c(0, 2), 1L, 0L),
      Edu_Higher  = ifelse(!is.na(zap_num(raeducl)) & zap_num(raeducl) >= 3, 1L, 0L),
      Ever_Smoked = ifelse(!is.na(zap_num(smokev))  & zap_num(smokev)  == 1, 1L, 0L),
      ipw_weight  = as.numeric(ifelse(is.na(ipw_weight), 1, ipw_weight)),
      State       = relevel(factor(State, levels = c("1", "2", "3", "4")), ref = "1")
    ) %>%
    filter(!is.na(Exact_Baseline_Age), !is.na(true_followup_years), true_followup_years > 0)
  
  if (is_share) df <- df %>% left_join(sh_joint_ipw_dict, by = "Subject_ID")
  set.seed(2026)
  df$fup_j <- df$true_followup_years + runif(nrow(df), 0, 1e-4)
  df
}

surv_share_full  <- build_master_surv(share_ready,  share_base,  "mergeid", followup_meta_list$SHARE,  rockwood_fi_list$SHARE,  "SHARE (Europe)", is_share = TRUE)
surv_share_deriv <- surv_share_full %>% filter(Is_Derivation)  %>% mutate(Cohort_Name = "SHARE (Derivation)")
surv_share_ival  <- surv_share_full %>% filter(!Is_Derivation) %>% mutate(Cohort_Name = "SHARE (Internal Val)")
surv_hrs         <- build_master_surv(hrs_ready,    hrs_base,    "hhidpn",  followup_meta_list$HRS,    rockwood_fi_list$HRS,    "HRS (USA)",      is_share = FALSE)
surv_charls      <- build_master_surv(charls_ready, charls_base, "ID",      followup_meta_list$CHARLS, rockwood_fi_list$CHARLS, "CHARLS (China)", is_share = FALSE)

# Train frozen 19-item Elastic Net Cox on SHARE derivation cohort
set.seed(2026)
cv_enet19 <- cv.glmnet(
  x = as.matrix(surv_share_deriv[, core_features]),
  y = Surv(surv_share_deriv$fup_j, surv_share_deriv$death_status),
  family = "cox", weights = surv_share_deriv$ipw_weight, alpha = 0.5, nfolds = 10
)
add_enet <- function(d) {
  d$ENet19_Score <- as.numeric(predict(cv_enet19, newx = as.matrix(d[, core_features]), s = "lambda.min", type = "link"))
  d
}
surv_share_full  <- add_enet(surv_share_full)
surv_share_deriv <- add_enet(surv_share_deriv)
surv_share_ival  <- add_enet(surv_share_ival)
surv_hrs         <- add_enet(surv_hrs)
surv_charls      <- add_enet(surv_charls)

cohorts_eval <- list(
  "SHARE (Derivation)"   = surv_share_deriv,
  "SHARE (Internal Val)" = surv_share_ival,
  "SHARE (Full)"         = surv_share_full,
  "HRS (USA)"            = surv_hrs,
  "CHARLS (China)"       = surv_charls
)

# Overall IPW-weighted KM curves with truncation, 95% CI, and Number at Risk
km_sh_df <- prep_km_step_data(surv_share_full, max_t = 12)
km_hr_df <- prep_km_step_data(surv_hrs,        max_t = 15)
km_ch_df <- prep_km_step_data(surv_charls,     max_t = 9)
y_lo_west <- max(0, floor(min(c(km_sh_df$conf.low, km_hr_df$conf.low), na.rm = TRUE) * 20) / 20)
y_lo_ch   <- max(0, floor(min(km_ch_df$conf.low, na.rm = TRUE) * 20) / 20)

make_overall_km_panel <- function(df, step_df, max_t, t_breaks, y_lo, title_txt, subtitle_txt, show_y_title) {
  df$State_Label <- factor(paste0("State ", df$State), levels = names(pub_state_colors))
  fit_sc <- coxph(Surv(true_followup_years, death_status) ~ State_Label, data = df, weights = ipw_weight)
  p_val  <- summary(fit_sc)$robscore["pvalue"]
  p_str  <- ifelse(is.na(p_val) | p_val < 0.001, "Weighted P < 0.001", sprintf("Weighted P = %.3f", p_val))
  
  ggplot(step_df, aes(x = time, y = estimate, color = State_Label, fill = State_Label)) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.14, color = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.95) +
    scale_color_manual(values = pub_state_colors, drop = FALSE) +
    scale_fill_manual(values = pub_state_colors, drop = FALSE) +
    scale_x_continuous(limits = c(-max_t * 0.05, max_t * 1.05), breaks = t_breaks) +
    scale_y_continuous(limits = c(y_lo, 1.005), expand = c(0.01, 0)) +
    annotate("text", x = 0, y = y_lo + (1 - y_lo) * 0.06,
             label = p_str, hjust = 0, size = 3.5, color = "#CC3311", fontface = "italic") +
    theme_minimal(base_size = 11) +
    labs(title = title_txt, subtitle = subtitle_txt, x = "Follow-up (Years)",
         y = if (show_y_title) "IPW-Weighted Survival Probability" else NULL, color = "Manifold State") +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
          plot.subtitle = element_text(hjust = 0.5, size = 9.5, color = "#444444"),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
          panel.grid.minor = element_blank())
}

p_km_sh <- make_overall_km_panel(surv_share_full, km_sh_df, 12, c(0, 3, 6, 9, 12), y_lo_west,
                                 sprintf("SHARE (Europe, N=%s)", format(nrow(surv_share_full), big.mark = ",")),
                                 "Truncated at 12 years (95% CI shaded)", TRUE)
p_km_hr <- make_overall_km_panel(surv_hrs, km_hr_df, 15, c(0, 3, 6, 9, 12, 15), y_lo_west,
                                 sprintf("HRS (USA, N=%s)", format(nrow(surv_hrs), big.mark = ",")),
                                 "Truncated at 15 years (95% CI shaded)", FALSE)
p_km_ch <- make_overall_km_panel(surv_charls, km_ch_df, 9, c(0, 3, 6, 9), y_lo_ch,
                                 sprintf("CHARLS (China, N=%s)", format(nrow(surv_charls), big.mark = ",")),
                                 sprintf("Zoomed Y-axis (%.2f-1.00) | 9 years", y_lo_ch), FALSE)

rt_sh <- build_risk_table_plot(surv_share_full, c(0, 3, 6, 9, 12),     12, TRUE)
rt_hr <- build_risk_table_plot(surv_hrs,        c(0, 3, 6, 9, 12, 15), 15, FALSE)
rt_ch <- build_risk_table_plot(surv_charls,     c(0, 3, 6, 9),          9, FALSE)

fig_km_overall <- (p_km_sh | p_km_hr | p_km_ch) / (rt_sh$plot | rt_hr$plot | rt_ch$plot) +
  plot_layout(heights = c(4.3, 1.35), guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out_dir, "Panel_03_1_KM_Overall_Weighted.pdf"),
       plot = fig_km_overall, width = 14.5, height = 6.2, device = cairo_pdf)

# Multivariable-adjusted overall & 13-subgroup Cox + random-effects meta-analysis
subgroup_defs <- list(
  "Overall"           = list(filter_expr = quote(TRUE),                     drop_cov = NULL),
  "Age < 70"          = list(filter_expr = quote(Exact_Baseline_Age < 70),  drop_cov = NULL),
  "Age >= 70"         = list(filter_expr = quote(Exact_Baseline_Age >= 70), drop_cov = NULL),
  "Male"              = list(filter_expr = quote(Sex_Female == 0),          drop_cov = "Sex_Female"),
  "Female"            = list(filter_expr = quote(Sex_Female == 1),          drop_cov = "Sex_Female"),
  "Edu: Higher"       = list(filter_expr = quote(Edu_Higher == 1),          drop_cov = "Edu_Higher"),
  "Edu: Lower"        = list(filter_expr = quote(Edu_Higher == 0),          drop_cov = "Edu_Higher"),
  "Smoker"            = list(filter_expr = quote(Ever_Smoked == 1),         drop_cov = "Ever_Smoked"),
  "Non-Smoker"        = list(filter_expr = quote(Ever_Smoked == 0),         drop_cov = "Ever_Smoked"),
  "Hypertension: Yes" = list(filter_expr = quote(base_hibpe_num == 1),      drop_cov = NULL),
  "Hypertension: No"  = list(filter_expr = quote(base_hibpe_num == 0),      drop_cov = NULL),
  "Diabetes: Yes"     = list(filter_expr = quote(base_diabe_num == 1),      drop_cov = NULL),
  "Diabetes: No"      = list(filter_expr = quote(base_diabe_num == 0),      drop_cov = NULL)
)

all_covs <- c("Exact_Baseline_Age", "Sex_Female", "Edu_Higher", "Ever_Smoked")
subgroup_cox_res <- data.frame()

for (cn in names(cohorts_eval)) {
  df_c    <- cohorts_eval[[cn]]
  sg_loop <- if (cn %in% c("SHARE (Derivation)", "SHARE (Internal Val)")) "Overall" else names(subgroup_defs)
  for (sg in sg_loop) {
    spec  <- subgroup_defs[[sg]]
    sub_d <- df_c %>% filter(eval(spec$filter_expr))
    if (nrow(sub_d) < 50 || sum(sub_d$death_status) < 15) next
    covs_use <- setdiff(all_covs, spec$drop_cov)
    covs_use <- covs_use[sapply(covs_use, function(v) length(unique(na.omit(sub_d[[v]]))) > 1)]
    f_sg   <- as.formula(paste("Surv(true_followup_years, death_status) ~ State +", paste(covs_use, collapse = " + ")))
    fit_sg <- tryCatch(coxph(f_sg, data = sub_d, weights = ipw_weight), error = function(e) NULL)
    if (!is.null(fit_sg)) {
      td     <- tidy(fit_sg, exponentiate = TRUE, conf.int = TRUE) %>% filter(grepl("^State", term), !is.na(estimate))
      sm     <- summary(fit_sg)$coefficients
      se_col <- if ("robust se" %in% colnames(sm)) "robust se" else "se(coef)"
      for (k in seq_len(nrow(td))) {
        tm <- td$term[k]
        subgroup_cox_res <- bind_rows(subgroup_cox_res, data.frame(
          Cohort = cn, Subgroup = sg, State = gsub("State", "", tm),
          N = nrow(sub_d), Events = sum(sub_d$death_status),
          HR = td$estimate[k], CI_Low = td$conf.low[k], CI_High = td$conf.high[k],
          SE_LogHR = sm[tm, se_col], P_val = td$p.value[k], stringsAsFactors = FALSE
        ))
      }
    }
  }
}

meta_subgroup_res <- data.frame()
for (st in c("2", "3", "4")) {
  for (sg in names(subgroup_defs)) {
    md <- subgroup_cox_res %>% filter(Cohort %in% c("SHARE (Full)", "HRS (USA)", "CHARLS (China)"),
                                      State == st, Subgroup == sg)
    if (nrow(md) >= 2) {
      mf <- suppressWarnings(metagen(TE = log(md$HR), seTE = md$SE_LogHR, studlab = md$Cohort,
                                     sm = "HR", fixed = FALSE, random = TRUE))
      meta_subgroup_res <- bind_rows(meta_subgroup_res, data.frame(
        Cohort = "Pooled (Meta-Analysis)", Subgroup = sg, State = st,
        N = sum(md$N), Events = sum(md$Events),
        HR = exp(mf$TE.random), CI_Low = exp(mf$lower.random), CI_High = exp(mf$upper.random),
        SE_LogHR = mf$seTE.random, P_val = mf$pval.random,
        I2_Pct = round(mf$I2 * 100, 1), P_Het = mf$pval.Q, stringsAsFactors = FALSE
      ))
    }
  }
}
subgroup_full_table <- bind_rows(subgroup_cox_res, meta_subgroup_res)

sg_plot_df <- subgroup_full_table %>%
  filter(Cohort %in% c("SHARE (Full)", "HRS (USA)", "CHARLS (China)", "Pooled (Meta-Analysis)")) %>%
  mutate(
    Subgroup    = factor(Subgroup, levels = rev(names(subgroup_defs))),
    Cohort      = factor(Cohort, levels = c("SHARE (Full)", "HRS (USA)", "CHARLS (China)", "Pooled (Meta-Analysis)")),
    State_Label = factor(paste0("State ", State), levels = c("State 2", "State 3", "State 4")),
    Y_pos       = as.numeric(Subgroup) + c("State 2" = 0.26, "State 3" = 0, "State 4" = -0.26)[as.character(State_Label)],
    CI_Low_plt  = pmax(CI_Low, 0.36),
    CI_High_plt = pmin(CI_High, 7.6),
    Text_X      = pmin(CI_High, 7.2) * 1.10
  )

fig_sg_forest <- ggplot(sg_plot_df, aes(y = Y_pos)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey55", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = CI_Low_plt, xmax = CI_High_plt, color = State_Label), height = 0, linewidth = 0.65) +
  geom_point(aes(x = pmin(pmax(HR, 0.36), 7.6), color = State_Label), size = 1.9) +
  geom_text(aes(x = Text_X, label = sprintf("%.2f (%.2f-%.2f)", HR, CI_Low, CI_High), color = State_Label),
            size = 2.65, fontface = "bold", hjust = 0, show.legend = FALSE) +
  scale_color_manual(values = pub_state_colors[c("State 2", "State 3", "State 4")]) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4, 8), limits = c(0.35, 28), labels = function(x) as.character(x)) +
  scale_y_continuous(breaks = seq_along(levels(sg_plot_df$Subgroup)),
                     labels = levels(sg_plot_df$Subgroup), expand = c(0.02, 0.4)) +
  facet_wrap(~ Cohort, nrow = 1) +
  theme_minimal(base_size = 11) +
  labs(title = "Multivariable-Adjusted Subgroup Mortality Analysis & Random-Effects Meta-Analysis",
       subtitle = "Adjusted for Age, Sex, Education, Smoking & IPW | Reference: State 1",
       x = "Adjusted Hazard Ratio (95% CI, Log Scale)", y = NULL, color = "Manifold State") +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 11),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
        plot.margin = margin(t = 12, r = 16, b = 10, l = 24))
ggsave(file.path(out_dir, "Panel_03_2_Subgroup_Forest_Meta.pdf"),
       plot = fig_sg_forest, width = 18.0, height = 9.8, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 4. 15 Fair Comparator Models, Parallel OOB Bootstrap Delta-C, NRI/IDI & Within-FI
# ------------------------------------------------------------------------------
cat("  [4/6] Benchmarking 15 fair comparator models (IJ + OOB Bootstrap + 5-yr NRI/IDI)...\n")

cov_str    <- "Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked"
feat19_str <- paste(core_features, collapse = " + ")
make_clean_formula <- function(rhs) {
  f <- as.formula(paste("survival::Surv(fup_j, death_status) ~", rhs))
  environment(f) <- globalenv()
  f
}

model_formulas <- list(
  "M1_Cov"            = make_clean_formula(cov_str),
  "M2_FI6"            = make_clean_formula(paste(cov_str, "+ FI_6")),
  "M2a_FI19"          = make_clean_formula(paste(cov_str, "+ FI_19")),
  "M2b_Linear19"      = make_clean_formula(paste(cov_str, "+", feat19_str)),
  "M2b_ENet19"        = make_clean_formula(paste(cov_str, "+ ENet19_Score")),
  "M2c_PCA_Kmeans"    = make_clean_formula(paste(cov_str, "+ PC1 + PC2 + Kmeans_Cluster")),
  "M2d_Rockwood38"    = make_clean_formula(paste(cov_str, "+ Rockwood_FI")),
  "M2e_RockwoodNoDis" = make_clean_formula(paste(cov_str, "+ Rockwood_FI_NoDisease")),
  "M3_Manifold"       = make_clean_formula(paste(cov_str, "+ State + Pseudotime_Norm")),
  "M5_vs_FI6"         = make_clean_formula(paste(cov_str, "+ FI_6 + State + Pseudotime_Norm")),
  "M5a_vs_FI19"       = make_clean_formula(paste(cov_str, "+ FI_19 + State + Pseudotime_Norm")),
  "M5b_vs_Linear19"   = make_clean_formula(paste(cov_str, "+", feat19_str, "+ State + Pseudotime_Norm")),
  "M5c_vs_PCA"        = make_clean_formula(paste(cov_str, "+ PC1 + PC2 + Kmeans_Cluster + State + Pseudotime_Norm")),
  "M5d_vs_Rock38"     = make_clean_formula(paste(cov_str, "+ Rockwood_FI + State + Pseudotime_Norm")),
  "M5e_vs_RockNoDis"  = make_clean_formula(paste(cov_str, "+ Rockwood_FI_NoDisease + State + Pseudotime_Norm"))
)

comparison_pairs <- list(
  list(label = "Manifold added to 6-item FI",              m0 = "M2_FI6",            m1 = "M5_vs_FI6"),
  list(label = "Manifold added to 19-item FI",             m0 = "M2a_FI19",          m1 = "M5a_vs_FI19"),
  list(label = "Manifold added to 19-item Linear Cox",     m0 = "M2b_Linear19",      m1 = "M5b_vs_Linear19"),
  list(label = "Manifold added to PCA+Kmeans",             m0 = "M2c_PCA_Kmeans",    m1 = "M5c_vs_PCA"),
  list(label = "Manifold added to 38-item Rockwood FI",    m0 = "M2d_Rockwood38",    m1 = "M5d_vs_Rock38"),
  list(label = "Manifold added to No-Disease Rockwood FI", m0 = "M2e_RockwoodNoDis", m1 = "M5e_vs_RockNoDis"),
  list(label = "Manifold alone vs 19-item FI",             m0 = "M2a_FI19",          m1 = "M3_Manifold"),
  list(label = "Manifold alone vs 19-item ENet",           m0 = "M2b_ENet19",        m1 = "M3_Manifold"),
  list(label = "Manifold alone vs PCA+Kmeans",             m0 = "M2c_PCA_Kmeans",    m1 = "M3_Manifold"),
  list(label = "Manifold alone vs 38-item Rockwood FI",    m0 = "M2d_Rockwood38",    m1 = "M3_Manifold")
)

oob_boot_worker <- function(b) {
  set.seed(202600 + b)
  idx <- sample.int(n_w, n_w, replace = TRUE)
  oob <- setdiff(seq_len(n_w), unique(idx))
  if (length(oob) < 100) return(NA_real_)
  tryCatch({
    tr <- df_min_w[idx, , drop = FALSE]; te <- df_min_w[oob, , drop = FALSE]
    m0 <- survival::coxph(f0_w, data = tr, weights = ipw_weight)
    m1 <- survival::coxph(f1_w, data = tr, weights = ipw_weight)
    p0 <- predict(m0, newdata = te, type = "lp")
    p1 <- predict(m1, newdata = te, type = "lp")
    cc <- survival::concordance(survival::Surv(te$fup_j, te$death_status) ~ p0 + p1,
                                weights = te$ipw_weight, reverse = TRUE)
    as.numeric(cc$concordance[2] - cc$concordance[1])
  }, error = function(e) NA_real_)
}
environment(oob_boot_worker) <- globalenv()

compare_models_ci <- function(df, f0, f1, B = 500, cl = NULL) {
  cols_min <- unique(c(all.vars(f0), all.vars(f1), "ipw_weight"))
  df_min   <- as.data.frame(df[, cols_min, drop = FALSE])
  
  lp0 <- predict(coxph(f0, data = df_min, weights = ipw_weight), type = "lp")
  lp1 <- predict(coxph(f1, data = df_min, weights = ipw_weight), type = "lp")
  cp  <- concordance(Surv(df_min$fup_j, df_min$death_status) ~ lp0 + lp1,
                     weights = df_min$ipw_weight, reverse = TRUE)
  c0 <- unname(cp$concordance[1]); c1 <- unname(cp$concordance[2])
  dc_app <- c1 - c0
  se_ij  <- sqrt(max(0, as.numeric(c(-1, 1) %*% cp$var %*% c(-1, 1))))
  
  n <- nrow(df_min)
  if (!is.null(cl)) {
    df_min_w <- df_min; f0_w <- f0; f1_w <- f1; n_w <- n
    clusterExport(cl, varlist = c("df_min_w", "f0_w", "f1_w", "n_w"), envir = environment())
    boots <- unlist(parLapply(cl, seq_len(B), oob_boot_worker))
  } else {
    assign("df_min_w", df_min, envir = globalenv()); assign("f0_w", f0, envir = globalenv())
    assign("f1_w", f1, envir = globalenv()); assign("n_w", n, envir = globalenv())
    boots <- sapply(seq_len(B), oob_boot_worker)
  }
  boots <- boots[!is.na(boots)]
  b_ci  <- quantile(boots, c(0.025, 0.975), names = FALSE)
  b_p   <- max(2 * min(mean(boots <= 0), mean(boots >= 0)), 1 / (length(boots) + 1))
  
  data.frame(
    N = n, Events = sum(df_min$death_status), C_Base = c0, C_New = c1,
    Delta_C_App = dc_app, IJ_Low = dc_app - 1.96 * se_ij, IJ_High = dc_app + 1.96 * se_ij,
    IJ_P = ifelse(se_ij > 0, 2 * pnorm(-abs(dc_app / se_ij)), NA_real_),
    Delta_C_OOB = mean(boots), Boot_Low = b_ci[1], Boot_High = b_ci[2], Boot_P = min(b_p, 1.0),
    stringsAsFactors = FALSE
  )
}

run_nri_idi_ci <- function(df, f0, f1, t0_val = 5.0, npert = 200) {
  mm0 <- model.matrix(f0, data = df)[, -1, drop = FALSE]
  mm1 <- model.matrix(f1, data = df)[, -1, drop = FALSE]
  mm0 <- mm0[, apply(mm0, 2, var) > 0, drop = FALSE]
  mm1 <- mm1[, apply(mm1, 2, var) > 0, drop = FALSE]
  ind <- as.matrix(data.frame(time = df$fup_j, status = df$death_status))
  
  ext_m <- function(v) {
    est <- if (length(v) >= 1) as.numeric(v[1]) else NA_real_
    lo  <- if (length(v) >= 2) as.numeric(v[2]) else NA_real_
    hi  <- if (length(v) >= 3) as.numeric(v[3]) else NA_real_
    pv  <- if (length(v) >= 4) pmin(as.numeric(v[4]), 1.0) else NA_real_
    c(est = est, lo = lo, hi = hi, pv = pv)
  }
  tryCatch({
    set.seed(2026)
    obj <- IDI.INF(ind, mm0, mm1, t0 = t0_val, npert = npert)
    m1 <- ext_m(obj$m1); m2 <- ext_m(obj$m2)
    data.frame(IDI = unname(m1["est"]), IDI_Low = unname(m1["lo"]), IDI_High = unname(m1["hi"]), IDI_P = unname(m1["pv"]),
               NRI = unname(m2["est"]), NRI_Low = unname(m2["lo"]), NRI_High = unname(m2["hi"]), NRI_P = unname(m2["pv"]),
               stringsAsFactors = FALSE)
  }, error = function(e) {
    data.frame(IDI = NA_real_, IDI_Low = NA_real_, IDI_High = NA_real_, IDI_P = NA_real_,
               NRI = NA_real_, NRI_Low = NA_real_, NRI_High = NA_real_, NRI_P = NA_real_)
  })
}

fair_model_table <- data.frame(); fair_delta_table <- data.frame(); fair_nri_table <- data.frame()

cl <- if (N_CORES > 1L) makeCluster(N_CORES) else NULL
tryCatch({
  if (!is.null(cl)) clusterEvalQ(cl, library(survival))
  
  for (cn in names(cohorts_eval)) {
    df_c    <- cohorts_eval[[cn]]
    B_use   <- if (nrow(df_c) > 40000) N_BOOT_BIG else N_BOOT_MAIN
    eval_t  <- c(1.5, 3.0, 5.0); eval_t <- eval_t[eval_t < max(df_c$fup_j, na.rm = TRUE)]
    run_roc <- cn %in% c("SHARE (Derivation)", "HRS (USA)", "CHARLS (China)")
    
    for (mn in names(model_formulas)) {
      df_m <- if (grepl("Rockwood38|Rock38", mn)) df_c %>% filter(!is.na(Rockwood_FI)) else
        if (grepl("RockwoodNoDis|RockNoDis", mn)) df_c %>% filter(!is.na(Rockwood_FI_NoDisease)) else df_c
      lp_m  <- predict(coxph(model_formulas[[mn]], data = df_m, weights = ipw_weight), type = "lp")
      c_obj <- concordance(Surv(df_m$fup_j, df_m$death_status) ~ lp_m, weights = df_m$ipw_weight, reverse = TRUE)
      c_est <- unname(c_obj$concordance); c_se <- sqrt(c_obj$var)
      
      aucs <- c(NA_real_, NA_real_, NA_real_)
      if (run_roc) {
        ro <- tryCatch(timeROC(T = df_m$fup_j, delta = df_m$death_status, marker = lp_m,
                               cause = 1, times = eval_t, weighting = "marginal"), error = function(e) NULL)
        if (!is.null(ro)) aucs[seq_along(eval_t)] <- ro$AUC
      }
      fair_model_table <- bind_rows(fair_model_table, data.frame(
        Cohort = cn, Model = mn, N = nrow(df_m), Events = sum(df_m$death_status),
        C_Index = c_est, C_Low = c_est - 1.96 * c_se, C_High = c_est + 1.96 * c_se,
        AUC_1_5Y = aucs[1], AUC_3Y = aucs[2], AUC_5Y = aucs[3], stringsAsFactors = FALSE
      ))
    }
    
    for (pr in comparison_pairs) {
      df_p <- if (grepl("Rockwood38|Rock38", pr$m0)) df_c %>% filter(!is.na(Rockwood_FI)) else
        if (grepl("RockwoodNoDis|RockNoDis", pr$m0)) df_c %>% filter(!is.na(Rockwood_FI_NoDisease)) else df_c
      res_dc <- compare_models_ci(df_p, model_formulas[[pr$m0]], model_formulas[[pr$m1]], B = B_use, cl = cl)
      fair_delta_table <- bind_rows(fair_delta_table, res_dc %>% mutate(Cohort = cn, Comparison = pr$label, Base = pr$m0, New = pr$m1))
      
      if (cn %in% c("SHARE (Derivation)", "HRS (USA)", "CHARLS (China)") &&
          pr$m1 %in% c("M5_vs_FI6", "M5a_vs_FI19", "M5b_vs_Linear19", "M5c_vs_PCA", "M5d_vs_Rock38")) {
        res_nri <- run_nri_idi_ci(df_p, model_formulas[[pr$m0]], model_formulas[[pr$m1]], t0_val = 5.0, npert = N_PERT_IDI)
        fair_nri_table <- bind_rows(fair_nri_table, res_nri %>% mutate(Cohort = cn, Comparison = pr$label, N = nrow(df_p)))
      }
    }
    gc(verbose = FALSE)
  }
}, finally = {
  if (!is.null(cl)) try(stopCluster(cl), silent = TRUE)
})

# Within-tertile stratification (38-item Rockwood FI & 19-item FI, with continuous FI adjustment)
within_strata_res <- data.frame()
for (cn in c("SHARE (Full)", "HRS (USA)", "CHARLS (China)")) {
  df_s <- cohorts_eval[[cn]]
  for (st_nm in c("38-item Rockwood FI", "19-item FI")) {
    col_v <- if (st_nm == "38-item Rockwood FI") "Rockwood_FI" else "FI_19"
    d_sub <- df_s %>%
      filter(!is.na(.data[[col_v]])) %>%
      mutate(Stratum = factor(ntile(.data[[col_v]], 3), levels = 1:3, labels = c("Low (T1)", "Medium (T2)", "High (T3)")))
    
    for (lvl in levels(d_sub$Stratum)) {
      dl <- d_sub %>% filter(Stratum == lvl)
      cell_cnt <- dl %>% group_by(State) %>%
        summarise(Cell_N = n(), Cell_Events = sum(death_status), Mean_FI = mean(.data[[col_v]], na.rm = TRUE), .groups = "drop")
      
      fit_b4 <- tryCatch(coxph(Surv(true_followup_years, death_status) ~ State + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked,
                               data = dl, weights = ipw_weight), error = function(e) NULL)
      fit_cf <- if (st_nm == "38-item Rockwood FI") {
        tryCatch(coxph(Surv(true_followup_years, death_status) ~ State + Rockwood_FI + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked,
                       data = dl, weights = ipw_weight), error = function(e) NULL)
      } else NULL
      
      if (!is.null(fit_b4)) {
        td4 <- tidy(fit_b4, exponentiate = TRUE, conf.int = TRUE) %>% filter(grepl("^State", term))
        tdc <- if (!is.null(fit_cf)) tidy(fit_cf, exponentiate = TRUE, conf.int = TRUE) %>% filter(grepl("^State", term)) else NULL
        
        for (k in seq_len(nrow(td4))) {
          st_num <- gsub("State", "", td4$term[k])
          cs     <- cell_cnt %>% filter(as.character(State) == st_num)
          c_n    <- if (nrow(cs) > 0) cs$Cell_N[1] else 0L
          c_ev   <- if (nrow(cs) > 0) cs$Cell_Events[1] else 0L
          m_fi   <- if (nrow(cs) > 0) round(cs$Mean_FI[1], 3) else NA_real_
          
          adj_hr <- NA_real_; adj_lo <- NA_real_; adj_hi <- NA_real_; adj_p <- NA_real_
          if (!is.null(tdc) && c_ev > 0 && td4$term[k] %in% tdc$term) {
            rc <- tdc %>% filter(term == td4$term[k]) %>% slice(1)
            adj_hr <- rc$estimate; adj_lo <- rc$conf.low; adj_hi <- rc$conf.high; adj_p <- rc$p.value
          }
          
          within_strata_res <- bind_rows(within_strata_res, data.frame(
            Cohort = cn, Stratifier = st_nm, Stratum = lvl, State = paste0("State ", st_num),
            Cell_N = c_n, Cell_Events = c_ev, Mean_FI = m_fi,
            HR_Base4 = ifelse(c_ev == 0, NA_real_, td4$estimate[k]),
            LO_Base4 = ifelse(c_ev == 0, NA_real_, td4$conf.low[k]),
            HI_Base4 = ifelse(c_ev == 0, NA_real_, td4$conf.high[k]),
            P_Base4  = ifelse(c_ev == 0, NA_real_, td4$p.value[k]),
            HR_AdjContFI = adj_hr, LO_AdjContFI = adj_lo, HI_AdjContFI = adj_hi, P_AdjContFI = adj_p,
            stringsAsFactors = FALSE
          ))
        }
      }
    }
  }
}

# ------------------------------------------------------------------------------
# 5. Frozen SHARE-Derived Cox Coefficients External Validation & 5-Yr Calibration
# ------------------------------------------------------------------------------
cat("  [5/6] Running frozen SHARE external validation and 5-year calibration...\n")

ext_models_spec <- list(
  "M1_Cov"         = model_formulas[["M1_Cov"]],
  "M2a_FI19"       = model_formulas[["M2a_FI19"]],
  "M2b_Linear19"   = model_formulas[["M2b_Linear19"]],
  "M2d_Rockwood38" = model_formulas[["M2d_Rockwood38"]],
  "M3_Manifold"    = model_formulas[["M3_Manifold"]],
  "M5a_FI19_Manif" = model_formulas[["M5a_vs_FI19"]],
  "M5d_Rock_Manif" = model_formulas[["M5d_vs_Rock38"]]
)

frozen_fits <- list(); frozen_h0_5y <- list()
for (mn in names(ext_models_spec)) {
  tr_d  <- if (grepl("Rock", mn)) surv_share_deriv %>% filter(!is.na(Rockwood_FI)) else surv_share_deriv
  f_sh  <- coxph(ext_models_spec[[mn]], data = tr_d, weights = ipw_weight)
  frozen_fits[[mn]]  <- f_sh
  frozen_h0_5y[[mn]] <- calc_breslow_h0(tr_d$fup_j, tr_d$death_status, predict(f_sh, type = "lp"), tr_d$ipw_weight, 5.0)
}

eval_frozen_external <- function(te_d, mn, target_label, regime_label) {
  lp_froz <- as.numeric(predict(frozen_fits[[mn]], newdata = te_d, type = "lp"))
  co      <- concordance(Surv(te_d$fup_j, te_d$death_status) ~ lp_froz, weights = te_d$ipw_weight, reverse = TRUE)
  c_est   <- unname(co$concordance); c_se <- sqrt(co$var)
  
  fit_sl <- coxph(Surv(te_d$fup_j, te_d$death_status) ~ lp_froz, data = te_d, weights = ipw_weight)
  sm_sl  <- summary(fit_sl)$coefficients
  sl_est <- unname(coef(fit_sl)[1])
  sl_se  <- sm_sl[1, if ("robust se" %in% colnames(sm_sl)) "robust se" else "se(coef)"]
  
  obs_5y_all    <- 1 - summary(survfit(Surv(fup_j, death_status) ~ 1, data = te_d, weights = ipw_weight), times = 5.0, extend = TRUE)$surv[1]
  pred_5y_uncal <- 1 - exp(-frozen_h0_5y[[mn]] * exp(lp_froz))
  exp_5y_uncal  <- weighted.mean(pred_5y_uncal, te_d$ipw_weight, na.rm = TRUE)
  h0_ext_5y     <- calc_breslow_h0(te_d$fup_j, te_d$death_status, lp_froz, te_d$ipw_weight, 5.0)
  pred_5y_recal <- 1 - exp(-h0_ext_5y * exp(lp_froz))
  exp_5y_recal  <- weighted.mean(pred_5y_recal, te_d$ipw_weight, na.rm = TRUE)
  
  list(
    summary = data.frame(
      Regime = regime_label, Target_Cohort = target_label, Model = mn,
      N = nrow(te_d), Events = sum(te_d$death_status),
      Ext_C_Index = c_est, C_Low = c_est - 1.96 * c_se, C_High = c_est + 1.96 * c_se,
      Calib_Slope = sl_est, Slope_Low = sl_est - 1.96 * sl_se, Slope_High = sl_est + 1.96 * sl_se,
      Obs_5Y_Risk = obs_5y_all, Exp_5Y_Uncal = exp_5y_uncal,
      OE_Uncal = obs_5y_all / exp_5y_uncal, OE_Recal = obs_5y_all / exp_5y_recal,
      stringsAsFactors = FALSE
    ),
    lp = lp_froz, pred_uncal = pred_5y_uncal, pred_recal = pred_5y_recal
  )
}

ext_targets <- list("SHARE (Internal Val)" = surv_share_ival, "HRS (USA)" = surv_hrs, "CHARLS (China)" = surv_charls)
ext_val_summary <- data.frame(); ext_delta_c <- data.frame(); calib_plots_pub <- list()

for (i_t in seq_along(ext_targets)) {
  tn <- names(ext_targets)[i_t]; te_full <- ext_targets[[tn]]; lps_store <- list()
  
  for (mn in names(ext_models_spec)) {
    te_d <- if (grepl("Rock", mn)) te_full %>% filter(!is.na(Rockwood_FI)) else te_full
    ev   <- eval_frozen_external(te_d, mn, tn, "Primary (Cohort-Std + Frozen Beta)")
    ext_val_summary <- bind_rows(ext_val_summary, ev$summary)
    lps_store[[mn]] <- list(lp = ev$lp, df = te_d)
    
    if (mn == "M3_Manifold") {
      cal_base <- te_d %>% mutate(p_uncal = ev$pred_uncal, p_recal = ev$pred_recal, dec = ntile(ev$lp, 10))
      cal_df <- bind_rows(lapply(1:10, function(dd) {
        sd <- cal_base %>% filter(dec == dd)
        sf <- survfit(Surv(fup_j, death_status) ~ 1, data = sd, weights = ipw_weight)
        data.frame(dec = dd,
                   Pred_Uncal = weighted.mean(sd$p_uncal, sd$ipw_weight, na.rm = TRUE),
                   Pred_Recal = weighted.mean(sd$p_recal, sd$ipw_weight, na.rm = TRUE),
                   Observed   = 1 - summary(sf, times = 5.0, extend = TRUE)$surv[1])
      })) %>%
        pivot_longer(cols = c(Pred_Uncal, Pred_Recal), names_to = "Type", values_to = "Predicted") %>%
        mutate(Type = ifelse(Type == "Pred_Uncal", "Uncalibrated (Frozen SHARE H0)", "Baseline-Recalibrated (Frozen Beta)"))
      
      lim_max <- ceiling(max(c(cal_df$Predicted, cal_df$Observed), na.rm = TRUE) * 20) / 20
      calib_plots_pub[[i_t]] <- ggplot(cal_df, aes(x = Predicted, y = Observed, color = Type)) +
        geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
        geom_point(size = 2.3) + geom_line(linewidth = 0.9) +
        scale_color_manual(values = c("Uncalibrated (Frozen SHARE H0)" = "#44AA99",
                                      "Baseline-Recalibrated (Frozen Beta)" = "#CC3311")) +
        scale_x_continuous(labels = percent_format(1), limits = c(0, lim_max)) +
        scale_y_continuous(labels = percent_format(1), limits = c(0, lim_max)) +
        coord_fixed(ratio = 1) +
        theme_minimal(base_size = 11) +
        labs(title = tn,
             subtitle = sprintf("Ext. C = %.3f | Slope = %.2f | O/E: %.2f -> %.2f",
                                ev$summary$Ext_C_Index, ev$summary$Calib_Slope, ev$summary$OE_Uncal, ev$summary$OE_Recal),
             x = "Predicted 5-Year Mortality", y = if (i_t == 1) "Observed 5-Year Mortality" else NULL, color = NULL) +
        theme(plot.title = element_text(face = "bold", hjust = 0.5),
              panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))
    }
  }
  
  ext_pairs <- list(
    list(lbl = "Frozen M5a vs M2a (Manifold added to FI19)",   m0 = "M2a_FI19",       m1 = "M5a_FI19_Manif"),
    list(lbl = "Frozen M3 vs M2a (Manifold vs FI19)",          m0 = "M2a_FI19",       m1 = "M3_Manifold"),
    list(lbl = "Frozen M3 vs M2b (Manifold vs Linear19)",      m0 = "M2b_Linear19",   m1 = "M3_Manifold"),
    list(lbl = "Frozen M5d vs M2d (Manifold added to Rock38)", m0 = "M2d_Rockwood38", m1 = "M5d_Rock_Manif")
  )
  for (ep in ext_pairs) {
    d0 <- lps_store[[ep$m0]]; d1 <- lps_store[[ep$m1]]
    if (nrow(d0$df) == nrow(d1$df)) {
      cp <- concordance(Surv(d0$df$fup_j, d0$df$death_status) ~ d0$lp + d1$lp, weights = d0$df$ipw_weight, reverse = TRUE)
      dc <- unname(cp$concordance[2] - cp$concordance[1])
      se <- sqrt(max(0, as.numeric(c(-1, 1) %*% cp$var %*% c(-1, 1))))
      ext_delta_c <- bind_rows(ext_delta_c, data.frame(
        Target_Cohort = tn, Comparison = ep$lbl, C0 = unname(cp$concordance[1]), C1 = unname(cp$concordance[2]),
        Delta_C = dc, CI_Low = dc - 1.96 * se, CI_High = dc + 1.96 * se,
        P_val = ifelse(se > 0, 2 * pnorm(-abs(dc / se)), NA_real_), stringsAsFactors = FALSE
      ))
    }
  }
}

p_cal_comb <- (calib_plots_pub[[1]] | calib_plots_pub[[2]] | calib_plots_pub[[3]]) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "External 5-Year Calibration of Frozen SHARE-Derived Manifold Cox Model",
                  theme = theme(plot.title = element_text(size = 13.5, face = "bold", hjust = 0.5))) &
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "Panel_03_3_External_Calibration_5Y.pdf"),
       plot = p_cal_comb, width = 14, height = 5.0, device = cairo_pdf)

# End-to-end fully frozen sensitivity (frozen SHARE preproc + frozen manifold + frozen Cox beta)
apply_share_frozen_preproc <- function(raw_base_df) {
  mat_core <- raw_base_df %>% dplyr::select(all_of(core_features)) %>% mutate(across(everything(), zap_num))
  imp1     <- complete(mice(mat_core, m = 1, maxit = 1, method = "pmm", printFlag = FALSE, seed = 2026), 1)
  ry       <- zap_num(raw_base_df$rabyear); ry[is.na(ry)] <- share_frozen_preproc$med_rabyear
  rg_raw   <- zap_num(raw_base_df$ragender); sh_lvls <- share_frozen_preproc$gender_levels
  rg_fac   <- factor(ifelse(is.na(rg_raw), share_frozen_preproc$med_ragender,
                            ifelse(rg_raw == 0 & !("0" %in% sh_lvls), as.numeric(sh_lvls[2]), rg_raw)),
                     levels = sh_lvls)
  out_mat <- imp1
  for (feat in core_features) {
    prm   <- share_frozen_preproc$feature_params[[feat]]
    v_sc  <- (imp1[[feat]] - prm$raw_mean) / prm$raw_sd
    coefs <- prm$lm_coef
    pred_cov <- rep(unname(coefs["(Intercept)"]), length(v_sc))
    if ("cov_ry_sh" %in% names(coefs)) pred_cov <- pred_cov + unname(coefs["cov_ry_sh"]) * ry
    for (gt in grep("^cov_rg_sh", names(coefs), value = TRUE)) {
      pred_cov <- pred_cov + unname(coefs[gt]) * as.numeric(as.character(rg_fac) == sub("^cov_rg_sh", "", gt))
    }
    out_mat[[feat]] <- ((v_sc - pred_cov) - prm$resid_mean) / prm$resid_sd
  }
  out_mat
}

ext_e2e_summary <- data.frame()
for (es in list(list(label = "HRS (USA)", base = hrs_base, surv = surv_hrs, id = "hhidpn"),
                list(label = "CHARLS (China)", base = charls_base, surv = surv_charls, id = "ID"))) {
  froz_feat <- apply_share_frozen_preproc(es$base)
  froz_feat$Subject_ID <- as.character(es$base[[es$id]])
  froz_feat$State <- relevel(factor(predictions(predict(rf_state_sh, data = froz_feat)), levels = c("1", "2", "3", "4")), ref = "1")
  pt_raw_e2e <- as.numeric(predictions(predict(rf_pt_sh, data = froz_feat)))
  froz_feat$Pseudotime_Norm <- pmin(pmax((pt_raw_e2e - pt_min_global) / (pt_max_global - pt_min_global) * 100, 0), 100)
  al19_f <- froz_feat[, core_features]; for (rv in reverse_vars) al19_f[[rv]] <- -1 * al19_f[[rv]]
  froz_feat$FI_19 <- rowMeans(al19_f, na.rm = TRUE)
  
  te_e2e <- es$surv %>%
    dplyr::select(Subject_ID, Exact_Baseline_Age, Sex_Female, Edu_Higher, Ever_Smoked, fup_j, death_status, ipw_weight, Rockwood_FI) %>%
    inner_join(froz_feat %>% distinct(Subject_ID, .keep_all = TRUE), by = "Subject_ID")
  
  for (mn in c("M2a_FI19", "M2b_Linear19", "M3_Manifold", "M5a_FI19_Manif")) {
    ext_e2e_summary <- bind_rows(ext_e2e_summary, eval_frozen_external(te_e2e, mn, es$label, "End-to-End Fully Frozen")$summary)
  }
}

# ------------------------------------------------------------------------------
# 6. Continuous Coordinate Quartile HRs & 4-Knot RCS Mortality Trajectories
# ------------------------------------------------------------------------------
cat("  [6/6] Computing continuous coordinate quartile HRs and 4-knot RCS curves...\n")

rcs_pval_summary <- data.frame(); quartile_hr_summary <- data.frame()

for (cn in c("SHARE (Full)", "HRS (USA)", "CHARLS (China)")) {
  df_r <- cohorts_eval[[cn]]
  for (v_info in list(c("Pseudotime_Norm", "Anchored Pseudotime (0-100)"),
                      c("dim1", "DDRTree Component 1"),
                      c("dim2", "DDRTree Component 2"))) {
    vn <- v_info[1]; vl <- v_info[2]
    df_r$Q_tmp <- factor(ntile(df_r[[vn]], 4))
    td <- tidy(coxph(Surv(true_followup_years, death_status) ~ Q_tmp + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked,
                     data = df_r, weights = ipw_weight), exponentiate = TRUE, conf.int = TRUE) %>% filter(grepl("^Q_tmp", term))
    
    quartile_hr_summary <- bind_rows(
      quartile_hr_summary,
      data.frame(Cohort = cn, Metric = vl, Quartile = "Q1 (Ref)", HR = 1.0, CI_Low = 1.0, CI_High = 1.0,
                 HR_95CI = "1.00 (Reference)", P_val = "-", stringsAsFactors = FALSE),
      data.frame(Cohort = cn, Metric = vl, Quartile = paste0("Q", gsub("Q_tmp", "", td$term)),
                 HR = td$estimate, CI_Low = td$conf.low, CI_High = td$conf.high,
                 HR_95CI = sprintf("%.2f (%.2f-%.2f)", td$estimate, td$conf.low, td$conf.high),
                 P_val = ifelse(td$p.value < 0.001, "<0.001", sprintf("%.3f", td$p.value)), stringsAsFactors = FALSE)
    )
  }
  
  rcs_df_clean <- as.data.frame(df_r %>% dplyr::select(true_followup_years, death_status, Pseudotime_Norm, dim1, dim2,
                                                       Exact_Baseline_Age, Sex_Female, Edu_Higher, Ever_Smoked, ipw_weight))
  assign("dd_rcs", datadist(rcs_df_clean), envir = .GlobalEnv)
  options(datadist = "dd_rcs")
  
  make_rcs_panel <- function(var_nm, var_lbl, col_hex, show_y = FALSE) {
    fit_r  <- cph(as.formula(paste0("Surv(true_followup_years, death_status) ~ rcs(", var_nm,
                                    ", 4) + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked")),
                  data = rcs_df_clean, weights = ipw_weight, x = TRUE, y = TRUE)
    av     <- anova(fit_r)
    p_nl   <- av[grep("Nonlinear", rownames(av))[1], "P"]
    str_nl <- ifelse(p_nl < 0.001, "P-nonlinear < 0.001", sprintf("P-nonlinear = %.3f", p_nl))
    rcs_pval_summary <<- bind_rows(rcs_pval_summary, data.frame(Cohort = cn, Variable = var_lbl, P_Nonlinear = str_nl))
    pr <- as.data.frame(Predict(fit_r, name = var_nm, ref.zero = TRUE, fun = exp))
    
    ggplot(pr, aes(x = .data[[var_nm]], y = yhat)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), fill = col_hex, alpha = 0.2) +
      geom_line(color = col_hex, linewidth = 1.1) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "black", linewidth = 0.5) +
      scale_y_continuous(trans = "log10", breaks = c(0.25, 0.5, 1, 2, 4, 8)) +
      coord_cartesian(ylim = c(0.25, 8.5)) +
      theme_minimal(base_size = 11) +
      labs(title = var_lbl, subtitle = str_nl, x = var_lbl, y = if (show_y) "Adjusted HR (Log Scale)" else NULL) +
      theme(plot.title = element_text(face = "bold", size = 10.5, hjust = 0.5),
            plot.subtitle = element_text(size = 9.5, hjust = 0.5),
            panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))
  }
  
  p_trip <- (make_rcs_panel("Pseudotime_Norm", "Anchored Pseudotime (0-100)", "#117733", TRUE) |
               make_rcs_panel("dim1", "DDRTree Component 1", "#CC3311", FALSE) |
               make_rcs_panel("dim2", "DDRTree Component 2", "#332288", FALSE)) +
    plot_annotation(title = sprintf("IPW-Weighted Multivariable RCS Mortality Trajectories (%s)", cn),
                    theme = theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5)))
  ggsave(file.path(out_dir, sprintf("Panel_03_4_RCS_Triple_%s.pdf", gsub("[^A-Za-z0-9]", "_", cn))),
         plot = p_trip, width = 13.5, height = 4.4, device = cairo_pdf)
}

q_plot_df <- quartile_hr_summary %>%
  mutate(Cohort = factor(Cohort, levels = c("SHARE (Full)", "HRS (USA)", "CHARLS (China)")),
         Metric = factor(Metric, levels = c("Anchored Pseudotime (0-100)", "DDRTree Component 1", "DDRTree Component 2")),
         Quartile = factor(Quartile, levels = rev(c("Q1 (Ref)", "Q2", "Q3", "Q4"))))

fig_q_forest <- ggplot(q_plot_df, aes(y = Quartile)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey55", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = CI_Low, xmax = CI_High), height = 0, color = "#332288", linewidth = 0.7) +
  geom_point(aes(x = HR), color = "#332288", size = 2.2) +
  geom_text(aes(x = CI_High * 1.09, label = HR_95CI), size = 3.0, fontface = "bold", hjust = 0) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = c(0.42, 11.5), labels = function(x) as.character(x)) +
  facet_grid(Metric ~ Cohort) +
  theme_minimal(base_size = 11) +
  labs(title = "Quartile Mortality Hazard Ratios Across Continuous Manifold Coordinates",
       subtitle = "Adjusted for Age, Sex, Education, Smoking & IPW",
       x = "Adjusted Hazard Ratio (95% CI, Log Scale)", y = NULL) +
  theme(strip.text = element_text(face = "bold", size = 10),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        panel.grid.major.y = element_blank(), plot.title = element_text(face = "bold", hjust = 0.5))
ggsave(file.path(out_dir, "Panel_03_4_Quartile_Forest_AllCohorts.pdf"),
       plot = fig_q_forest, width = 14.5, height = 7.6, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 7. Save Assets & Export Tables
# ------------------------------------------------------------------------------
save(
  share_wave_audit, share_singlewave_smd, share_joint_ipw_sens,
  surv_share_full, surv_share_deriv, surv_share_ival, surv_hrs, surv_charls,
  pca_sh_fit, km_centers_sh, cv_enet19, frozen_fits, frozen_h0_5y,
  subgroup_full_table, fair_model_table, fair_delta_table, fair_nri_table,
  within_strata_res, ext_val_summary, ext_delta_c, ext_e2e_summary,
  quartile_hr_summary, rcs_pval_summary,
  file = file.path(out_dir, "Phase3A_1_Prognosis_Assets.RData")
)

write.csv(share_wave_audit,     file.path(out_dir, "Table_03_0A_SHARE_SingleWave_ByWave.csv"),       row.names = FALSE)
write.csv(share_singlewave_smd, file.path(out_dir, "Table_03_0B_SHARE_SingleWave_SMD.csv"),          row.names = FALSE)
write.csv(share_joint_ipw_sens, file.path(out_dir, "Table_03_0C_SHARE_Joint_IPW_Sensitivity.csv"),   row.names = FALSE)
write.csv(subgroup_full_table,  file.path(out_dir, "Table_03_1_Mortality_Overall_Subgroup_Meta.csv"),row.names = FALSE)
write.csv(fair_model_table,     file.path(out_dir, "Table_03_2A_FairComparators_CIndex_AUC.csv"),    row.names = FALSE)
write.csv(fair_delta_table,     file.path(out_dir, "Table_03_2B_Delta_CIndex_IJ_OOB_Bootstrap.csv"), row.names = FALSE)
write.csv(fair_nri_table,       file.path(out_dir, "Table_03_2C_NRI_IDI_5Y_with_95CI.csv"),          row.names = FALSE)
write.csv(within_strata_res,    file.path(out_dir, "Table_03_2D_Within_FairStrata_Manifold_HR.csv"), row.names = FALSE)
write.csv(ext_val_summary,      file.path(out_dir, "Table_03_3A_Frozen_SHARE_External_Val.csv"),     row.names = FALSE)
write.csv(ext_delta_c,          file.path(out_dir, "Table_03_3B_Frozen_SHARE_External_DeltaC.csv"),  row.names = FALSE)
write.csv(ext_e2e_summary,      file.path(out_dir, "Table_03_3C_EndToEnd_FullyFrozen_Sens.csv"),     row.names = FALSE)
write.csv(quartile_hr_summary,  file.path(out_dir, "Table_03_4A_Updated_Quartile_HR.csv"),           row.names = FALSE)
write.csv(rcs_pval_summary,     file.path(out_dir, "Table_03_4B_Updated_RCS_Nonlinearity.csv"),      row.names = FALSE)

cat("[Script 03] Completed successfully. All assets saved to results/03_mortality_prognosis/.\n")