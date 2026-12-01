# ==============================================================================
# Script 04: Competing-Risk Chronic Disease Analysis (8 Non-Cancer Diseases),
#            Fair Comparator Benchmarking, True Leave-One-Domain-Out (LOO)
#            DDRTree Sensitivity, Out-of-Sample <75y DCA & 2D Risk Topography
#
# Inputs (from Scripts 01-03 and ./data/):
#   - ./results/01_harmonization/Stage0_Ready_For_DDRTree.RData
#   - ./results/01_harmonization/Stage0_Revision_Assets.RData
#   - ./results/02_manifold_topology/Phase2_Independent_Topology_Assets.RData
#   - ./results/03_mortality_prognosis/Phase3A_1_Prognosis_Assets.RData
#   - ./data/share.RData, hrs.RData, charls.RData, elsa.RData
#
# Outputs (written to ./results/04_competing_risks_loo_dca/):
#   - Phase3A_2_ChronicDis_LOO_DCA_Assets.RData
#   - CSV summary tables & publication-grade PDF figures
# ==============================================================================

suppressPackageStartupMessages({
  library(VGAM)
  library(monocle)
  library(igraph)
  library(vegan)
  library(ranger)
  library(survival)
  library(splines)
  library(broom)
  library(haven)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(viridis)
})

data_dir <- "data"
dir_01   <- file.path("results", "01_harmonization")
dir_02   <- file.path("results", "02_manifold_topology")
dir_03   <- file.path("results", "03_mortality_prognosis")
out_dir  <- file.path("results", "04_competing_risks_loo_dca")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Sensitivity parameters
N_LOO_DDR   <- 5000
N_PROC_PERM <- 499

pub_state_colors <- c("State 1" = "#332288", "State 2" = "#44AA99",
                      "State 3" = "#C99700", "State 4" = "#CC3311")

core_features <- c(
  "lgrip", "rgrip", "dressa", "batha", "eata", "beda", "toilta",
  "medsa", "moneya", "shopa", "mealsa", "chaira", "climsa",
  "lifta", "stoopa", "armsa", "dimea", "imrc", "dlrc"
)
reverse_vars <- c("lgrip", "rgrip", "imrc", "dlrc")
zap_num      <- function(x) suppressWarnings(as.numeric(haven::zap_labels(x)))

cat("[Script 04] Loading upstream assets from Scripts 01-03 and raw cohorts...\n")
load(file.path(dir_01, "Stage0_Ready_For_DDRTree.RData"))
load(file.path(dir_01, "Stage0_Revision_Assets.RData"))
load(file.path(dir_02, "Phase2_Independent_Topology_Assets.RData"))
load(file.path(dir_03, "Phase3A_1_Prognosis_Assets.RData"))
for (f_raw in c("share.RData", "hrs.RData", "charls.RData", "elsa.RData")) {
  load(file.path(data_dir, f_raw))
}

# Helper functions: weighted Breslow H0(t) and linear weighted kappa
calc_breslow_h0 <- function(time, status, lp, w, t_eval = 3.0) {
  ord <- order(time)
  t_s <- time[ord]; d_s <- status[ord]; w_s <- w[ord]
  risk_sum <- rev(cumsum(rev(exp(lp[ord]) * w_s)))
  ev_idx   <- which(d_s == 1 & t_s <= t_eval)
  if (length(ev_idx) == 0) return(0)
  sum(w_s[ev_idx] / risk_sum[match(t_s[ev_idx], t_s)])
}

calc_weighted_kappa <- function(x, y, k = 4) {
  ok <- !is.na(x) & !is.na(y)
  x <- factor(as.integer(as.character(x[ok])), levels = 1:k)
  y <- factor(as.integer(as.character(y[ok])), levels = 1:k)
  O <- as.matrix(table(x, y))
  n <- sum(O); if (n == 0) return(NA_real_)
  O <- O / n; E <- outer(rowSums(O), colSums(O))
  W <- abs(outer(1:k, 1:k, "-")) / (k - 1)
  denom <- sum(W * E); if (denom == 0) return(NA_real_)
  1 - sum(W * O) / denom
}

# ------------------------------------------------------------------------------
# 1. Build ELSA Master Dataset & Extract 8 Non-Cancer Chronic Disease Bundles
# ------------------------------------------------------------------------------
cat("  [1/6] Building ELSA analytic dataset and 8-disease longitudinal bundles...\n")

pt_min_g <- min(surv_share_deriv$Pseudotime, na.rm = TRUE)
pt_max_g <- max(surv_share_deriv$Pseudotime, na.rm = TRUE)

project_pca_km_04 <- function(df) {
  mat   <- as.matrix(df[, core_features]); storage.mode(mat) <- "numeric"
  pcs   <- predict(pca_sh_fit, newdata = mat)[, 1:2, drop = FALSE]
  dists <- sapply(1:4, function(k) (pcs[, 1] - km_centers_sh[k, 1])^2 + (pcs[, 2] - km_centers_sh[k, 2])^2)
  data.frame(
    PC1 = pcs[, 1], PC2 = pcs[, 2],
    Kmeans_Cluster = relevel(factor(apply(dists, 1, which.min), levels = c("1", "2", "3", "4")), ref = "1")
  )
}

build_elsa_master <- function() {
  df <- as.data.frame(elsa_ready) %>%
    mutate(Subject_ID = as.character(idauniqc)) %>%
    dplyr::select(-any_of(c("State", "Pseudotime", "dim1", "dim2")))
  for (col in core_features) df[[col]] <- as.numeric(df[[col]])
  
  df <- df %>%
    mutate(
      State           = relevel(factor(predictions(predict(rf_state_sh, data = .)), levels = c("1", "2", "3", "4")), ref = "1"),
      Pseudotime      = as.numeric(predictions(predict(rf_pt_sh, data = .))),
      dim1            = as.numeric(predictions(predict(rf_d1_sh, data = .))),
      dim2            = as.numeric(predictions(predict(rf_d2_sh, data = .))),
      Pseudotime_Norm = pmin(pmax((Pseudotime - pt_min_g) / (pt_max_g - pt_min_g) * 100, 0), 100)
    )
  al19 <- df[, core_features]
  for (rv in reverse_vars) al19[[rv]] <- -1 * al19[[rv]]
  df$FI_19 <- rowMeans(al19, na.rm = TRUE)
  pkm <- project_pca_km_04(df)
  df$PC1 <- pkm$PC1; df$PC2 <- pkm$PC2; df$Kmeans_Cluster <- pkm$Kmeans_Cluster
  
  df <- df %>%
    inner_join(followup_meta_list$ELSA %>%
                 dplyr::filter(flag_valid_surv_time) %>%
                 dplyr::select(Subject_ID, Exact_Baseline_Age, true_followup_years, death_status),
               by = "Subject_ID") %>%
    left_join(rockwood_fi_list$ELSA %>% dplyr::select(Subject_ID, Rockwood_FI, Rockwood_FI_NoDisease),
              by = "Subject_ID") %>%
    mutate(
      Cohort_Name = "ELSA (UK)",
      Sex_Female  = ifelse(zap_num(ragender) %in% c(0, 2), 1L, 0L),
      Edu_Higher  = ifelse(!is.na(zap_num(raeducl)) & zap_num(raeducl) >= 3, 1L, 0L),
      Ever_Smoked = ifelse(!is.na(zap_num(smokev))  & zap_num(smokev)  == 1, 1L, 0L),
      ipw_weight  = as.numeric(ifelse(is.na(ipw_weight), 1, ipw_weight))
    ) %>%
    dplyr::filter(!is.na(Exact_Baseline_Age), !is.na(true_followup_years), true_followup_years > 0)
  
  set.seed(2026)
  df$fup_j <- df$true_followup_years + runif(nrow(df), 0, 1e-4)
  df
}

surv_elsa <- build_elsa_master()

# 8 major non-cancer chronic diseases (cancer excluded across all analyses)
disease_dict <- c(
  "hibpe"        = "Hypertension",
  "diabe"        = "Diabetes",
  "hearte"       = "Heart Disease",
  "stroke"       = "Stroke",
  "lunge"        = "Chronic Lung Disease",
  "arthre"       = "Arthritis",
  "psyche"       = "Psychiatric Disorder",
  "dementia_any" = "Dementia / Memory Dis."
)
core_5_diseases <- c("dementia_any", "stroke", "hearte", "lunge", "psyche")
cog_pool        <- c("alzhe", "demene", "memrye", "alzdeme")

extract_cohort_disease_bundle <- function(raw_df, id_col, meta_df, surv_df) {
  meta_sub <- meta_df %>%
    dplyr::filter(Subject_ID %in% surv_df$Subject_ID) %>%
    distinct(Subject_ID, .keep_all = TRUE)
  
  base_rows <- raw_df %>%
    mutate(Subject_ID = as.character(.data[[id_col]]), wave_num = zap_num(wave)) %>%
    inner_join(meta_sub %>% dplyr::select(Subject_ID, base_wave),
               by = c("Subject_ID", "wave_num" = "base_wave")) %>%
    group_by(Subject_ID) %>% slice(1) %>% ungroup()
  
  out <- meta_sub %>%
    dplyr::select(Subject_ID, base_wave, base_date_yr, last_iw_date_yr, death_status, death_date_yr)
  
  for (d in c("hibpe", "diabe", "hearte", "stroke", "lunge", "arthre", "psyche")) {
    if (d %in% colnames(base_rows)) {
      bv <- zap_num(base_rows[[d]])
      b_tbl <- data.frame(Subject_ID = base_rows$Subject_ID,
                          b_val = ifelse(is.na(bv), NA_integer_, ifelse(bv > 0, 1L, 0L)),
                          stringsAsFactors = FALSE)
      out <- out %>% left_join(b_tbl, by = "Subject_ID")
      names(out)[names(out) == "b_val"] <- paste0("base_", d)
    } else {
      out[[paste0("base_", d)]] <- NA_integer_
    }
    ic <- paste0("inc_date_", d)
    out[[ic]] <- if (ic %in% colnames(meta_sub)) as.numeric(meta_sub[[ic]]) else NA_real_
  }
  
  cog_avail <- intersect(cog_pool, colnames(base_rows))
  if (length(cog_avail) > 0) {
    cmat <- sapply(cog_avail, function(v) zap_num(base_rows[[v]]))
    if (is.null(dim(cmat))) cmat <- matrix(cmat, ncol = 1)
    b_cog <- ifelse(rowSums(!is.na(cmat)) == 0, NA_integer_, ifelse(rowSums(cmat > 0, na.rm = TRUE) > 0, 1L, 0L))
    out <- out %>% left_join(data.frame(Subject_ID = base_rows$Subject_ID, base_dementia_any = b_cog, stringsAsFactors = FALSE),
                             by = "Subject_ID")
  } else {
    out$base_dementia_any <- NA_integer_
  }
  
  inc_cog_cols <- intersect(paste0("inc_date_", cog_pool), colnames(meta_sub))
  if (length(inc_cog_cols) > 0) {
    imat <- as.matrix(meta_sub[, inc_cog_cols, drop = FALSE]); storage.mode(imat) <- "numeric"
    out$inc_date_dementia_any <- apply(imat, 1, function(r) if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE))
  } else {
    out$inc_date_dementia_any <- NA_real_
  }
  
  out_join  <- out %>% dplyr::select(-death_status)
  drop_cols <- setdiff(colnames(out_join), "Subject_ID")
  surv_df %>% dplyr::select(-any_of(drop_cols)) %>% inner_join(out_join, by = "Subject_ID")
}

dis_cohorts <- list(
  "SHARE (Europe)" = list(df = extract_cohort_disease_bundle(share,  "mergeid",  followup_meta_list$SHARE,  surv_share_full), is_elsa = FALSE, tmax = 12, short = "SHARE"),
  "HRS (USA)"      = list(df = extract_cohort_disease_bundle(hrs,    "hhidpn",   followup_meta_list$HRS,    surv_hrs),        is_elsa = FALSE, tmax = 15, short = "HRS"),
  "CHARLS (China)" = list(df = extract_cohort_disease_bundle(charls, "ID",       followup_meta_list$CHARLS, surv_charls),     is_elsa = FALSE, tmax = 9,  short = "CHARLS"),
  "ELSA (UK)"      = list(df = extract_cohort_disease_bundle(elsa,   "idauniqc", followup_meta_list$ELSA,   surv_elsa),       is_elsa = TRUE,  tmax = 12, short = "ELSA")
)

prepare_disease_atrisk <- function(df, d_code, cutoff_yr = Inf) {
  b_col <- paste0("base_", d_code); i_col <- paste0("inc_date_", d_code)
  n_total <- nrow(df); b_vec <- df[[b_col]]
  n_prev <- sum(b_vec == 1L, na.rm = TRUE); n_miss_b <- sum(is.na(b_vec))
  
  d_ok <- df %>% dplyr::filter(.data[[b_col]] == 0L, !is.na(base_date_yr), base_date_yr < (cutoff_yr - 1 / 12))
  inc_dt   <- d_ok[[i_col]]
  death_dt <- d_ok$death_date_yr
  last_dt  <- pmin(d_ok$last_iw_date_yr, cutoff_yr, na.rm = TRUE)
  
  has_inc   <- !is.na(inc_dt) & (inc_dt > d_ok$base_date_yr) & (inc_dt <= cutoff_yr)
  has_death <- (d_ok$death_status == 1L) & !is.na(death_dt) & (death_dt > d_ok$base_date_yr) & (death_dt <= cutoff_yr)
  is_event  <- has_inc & (!has_death | inc_dt <= death_dt)
  is_death  <- !is_event & has_death
  
  t_yr <- ifelse(is_event, inc_dt - d_ok$base_date_yr,
                 ifelse(is_death, death_dt - d_ok$base_date_yr, last_dt - d_ok$base_date_yr))
  d_ok$t_dis_yr   <- t_yr
  d_ok$event_bin  <- as.integer(is_event)
  d_ok$death_comp <- as.integer(is_death)
  d_ok$status_fg  <- factor(ifelse(is_event, "event", ifelse(is_death, "death", "censor")),
                            levels = c("censor", "event", "death"))
  d_ok$t_fg_mo    <- pmax(round(t_yr * 12) / 12, 1 / 12)
  
  d_ok <- d_ok %>% dplyr::filter(!is.na(t_dis_yr) & t_dis_yr > 0)
  set.seed(2026)
  d_ok$t_dis_j <- d_ok$t_dis_yr + runif(nrow(d_ok), 0, 1e-4)
  list(data = d_ok, n_total = n_total, n_prev = n_prev, n_miss_b = n_miss_b)
}

# ------------------------------------------------------------------------------
# 2. Incident Chronic Disease Competing-Risk Models & CIF Curves
# ------------------------------------------------------------------------------
cat("  [2/6] Running IPW Fine-Gray / Cause-Specific Cox and CIF curves across 8 diseases...\n")

atrisk_detail_table <- data.frame()
disease_hr_table    <- data.frame()
cif_all_store       <- list()

fit_extract_state_model <- function(d_ar, method_type, cohort_lbl, d_code, d_lbl) {
  d_ar$State <- relevel(factor(d_ar$State, levels = c("1", "2", "3", "4")), ref = "1")
  covs  <- c("Exact_Baseline_Age", "Sex_Female", "Edu_Higher", "Ever_Smoked")
  covs  <- covs[sapply(covs, function(v) length(unique(na.omit(d_ar[[v]]))) > 1)]
  rhs_c <- paste(covs, collapse = " + ")
  
  fit_obj <- NULL
  if (method_type %in% c("Fine-Gray (IPW)", "Fine-Gray 2012-Censored (Sens)") && sum(d_ar$status_fg == "death") >= 5) {
    d_min  <- d_ar %>% mutate(fg_id = seq_len(n())) %>% dplyr::select(fg_id, t_fg_mo, status_fg, State, all_of(covs), ipw_weight)
    fg_dat <- tryCatch(finegray(as.formula(paste("Surv(t_fg_mo, status_fg) ~ fg_id + State +", rhs_c)),
                                data = d_min, etype = "event", weights = ipw_weight), error = function(e) NULL)
    if (!is.null(fg_dat)) {
      fg_dat  <- fg_dat %>% dplyr::filter(!is.na(fgwt) & fgwt > 0 & fgstop > fgstart)
      fit_obj <- tryCatch(coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~ State +", rhs_c)),
                                data = fg_dat, weights = fgwt, cluster = fg_id), error = function(e) NULL)
    }
  } else {
    fit_obj <- tryCatch(coxph(as.formula(paste("Surv(t_dis_yr, event_bin) ~ State +", rhs_c)),
                              data = d_ar, weights = ipw_weight), error = function(e) NULL)
  }
  
  if (is.null(fit_obj)) return(NULL)
  td <- broom::tidy(fit_obj, exponentiate = TRUE, conf.int = TRUE) %>% dplyr::filter(grepl("^State", term), !is.na(estimate))
  if (nrow(td) == 0) return(NULL)
  
  td %>% transmute(
    Cohort = cohort_lbl, Model_Type = method_type, Disease_Key = d_code, Disease = d_lbl,
    AtRisk_N = nrow(d_ar), Inc_Events = sum(d_ar$event_bin), Comp_Deaths = sum(d_ar$death_comp),
    State = gsub("State", "State ", term), Est = estimate, CI_Low = conf.low, CI_High = conf.high, P_val = p.value
  )
}

for (cn in names(dis_cohorts)) {
  spec <- dis_cohorts[[cn]]
  for (d_code in names(disease_dict)) {
    d_lbl <- disease_dict[[d_code]]
    prep  <- prepare_disease_atrisk(spec$df, d_code, cutoff_yr = Inf)
    d_ar  <- prep$data
    n_ev  <- sum(d_ar$event_bin); n_cd <- sum(d_ar$death_comp)
    py_tot <- sum(d_ar$t_dis_yr, na.rm = TRUE)
    
    atrisk_detail_table <- bind_rows(atrisk_detail_table, data.frame(
      Cohort = cn, Disease = d_lbl,
      Primary_Method   = ifelse(spec$is_elsa, "Cause-Specific Cox (IPW)", "Fine-Gray Competing Risk (IPW)"),
      Cohort_N         = prep$n_total, Base_Prev_Excl = prep$n_prev, Base_Miss_Excl = prep$n_miss_b,
      AtRisk_N         = nrow(d_ar), Incident_Events = n_ev,
      Competing_Deaths = ifelse(spec$is_elsa, NA_integer_, n_cd),
      Median_Fup_IQR   = sprintf("%.2f (%.2f-%.2f)", median(d_ar$t_dis_yr),
                                 quantile(d_ar$t_dis_yr, 0.25), quantile(d_ar$t_dis_yr, 0.75)),
      IR_per_1000PY    = round(n_ev / py_tot * 1000, 2),
      Covariates       = "Age, Sex, Education, Smoking + IPW", stringsAsFactors = FALSE
    ))
    
    if (nrow(d_ar) < 200 || n_ev < 25) next
    d_ar$State_Label <- factor(paste0("State ", d_ar$State), levels = names(pub_state_colors))
    
    if (!spec$is_elsa) {
      disease_hr_table <- bind_rows(
        disease_hr_table,
        fit_extract_state_model(d_ar, "Fine-Gray (IPW)", cn, d_code, d_lbl),
        fit_extract_state_model(d_ar, "Cause-Specific Cox (Sens)", cn, d_code, d_lbl)
      )
      aj_df <- broom::tidy(survfit(Surv(t_fg_mo, status_fg) ~ State_Label, data = d_ar, weights = ipw_weight)) %>%
        dplyr::filter(state == "event", time <= spec$tmax) %>%
        mutate(Cohort = cn, Disease = d_lbl,
               State_Label = factor(gsub("^State_Label=", "", strata), levels = names(pub_state_colors)),
               conf.low  = ifelse(is.na(conf.low),  estimate, pmax(0, conf.low)),
               conf.high = ifelse(is.na(conf.high), estimate, pmin(1, conf.high)))
    } else {
      disease_hr_table <- bind_rows(disease_hr_table, fit_extract_state_model(d_ar, "Cause-Specific Cox (Primary)", cn, d_code, d_lbl))
      d_2012 <- prepare_disease_atrisk(spec$df, d_code, cutoff_yr = 2012.958)$data
      if (nrow(d_2012) >= 200 && sum(d_2012$event_bin) >= 20) {
        disease_hr_table <- bind_rows(disease_hr_table, fit_extract_state_model(d_2012, "Fine-Gray 2012-Censored (Sens)", cn, d_code, d_lbl))
      }
      aj_df <- broom::tidy(survfit(Surv(t_fg_mo, event_bin) ~ State_Label, data = d_ar, weights = ipw_weight)) %>%
        dplyr::filter(time <= spec$tmax) %>%
        transmute(time, estimate = 1 - estimate,
                  conf.low  = ifelse(is.na(conf.high), 1 - estimate, pmax(0, 1 - conf.high)),
                  conf.high = ifelse(is.na(conf.low),  1 - estimate, pmin(1, 1 - conf.low)),
                  Cohort = cn, Disease = d_lbl,
                  State_Label = factor(gsub("^State_Label=", "", strata), levels = names(pub_state_colors)))
    }
    
    st_rows <- data.frame(time = 0, estimate = 0, conf.low = 0, conf.high = 0, Cohort = cn, Disease = d_lbl,
                          State_Label = factor(names(pub_state_colors), levels = names(pub_state_colors)))
    cif_all_store[[paste(cn, d_code, sep = "_")]] <- bind_rows(
      st_rows, aj_df %>% dplyr::select(time, estimate, conf.low, conf.high, Cohort, Disease, State_Label)
    ) %>% arrange(State_Label, time)
  }
}

disease_hr_table <- disease_hr_table %>% group_by(Cohort, Model_Type) %>% mutate(Q_FDR = p.adjust(P_val, method = "BH")) %>% ungroup()
cif_all_df       <- bind_rows(cif_all_store)

# Forest plot across all 4 cohorts (8 non-cancer chronic diseases)
dis_primary_df <- disease_hr_table %>%
  dplyr::filter((Cohort != "ELSA (UK)" & Model_Type == "Fine-Gray (IPW)") |
                  (Cohort == "ELSA (UK)" & Model_Type == "Cause-Specific Cox (Primary)")) %>%
  mutate(
    Cohort_Fac  = factor(recode(Cohort,
                                "SHARE (Europe)" = "SHARE (Europe)\nFine-Gray sdHR",
                                "HRS (USA)"      = "HRS (USA)\nFine-Gray sdHR",
                                "CHARLS (China)" = "CHARLS (China)\nFine-Gray sdHR",
                                "ELSA (UK)"      = "ELSA (UK)\nCause-Specific HR"),
                         levels = c("SHARE (Europe)\nFine-Gray sdHR", "HRS (USA)\nFine-Gray sdHR",
                                    "CHARLS (China)\nFine-Gray sdHR", "ELSA (UK)\nCause-Specific HR")),
    Disease     = factor(Disease, levels = rev(unname(disease_dict))),
    State_Label = factor(State, levels = c("State 2", "State 3", "State 4")),
    Y_pos       = as.numeric(Disease) + c("State 2" = 0.25, "State 3" = 0, "State 4" = -0.25)[as.character(State_Label)],
    Sig_Star    = case_when(Q_FDR < 0.001 ~ "***", Q_FDR < 0.01 ~ "**", Q_FDR < 0.05 ~ "*", TRUE ~ ""),
    Est_plt     = pmin(pmax(Est, 0.45), 5.2),
    LO_plt      = pmax(CI_Low, 0.45), HI_plt = pmin(CI_High, 5.2), Txt_X = pmin(CI_High, 5.0) * 1.08
  )

fig_dis_forest <- ggplot(dis_primary_df, aes(y = Y_pos)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey55", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = LO_plt, xmax = HI_plt, color = State_Label), height = 0, linewidth = 0.65) +
  geom_point(aes(x = Est_plt, color = State_Label), size = 1.9) +
  geom_text(aes(x = Txt_X, label = sprintf("%.2f (%.2f-%.2f)%s", Est, CI_Low, CI_High, Sig_Star),
                color = State_Label), size = 2.55, fontface = "bold", hjust = 0, show.legend = FALSE) +
  scale_color_manual(values = pub_state_colors[c("State 2", "State 3", "State 4")]) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = c(0.42, 18), labels = function(x) as.character(x)) +
  scale_y_continuous(breaks = seq_along(levels(dis_primary_df$Disease)), labels = levels(dis_primary_df$Disease)) +
  facet_wrap(~ Cohort_Fac, nrow = 1) +
  theme_minimal(base_size = 11) +
  labs(title = "Incident Chronic Disease Risks Across Frailty Manifold States (8 Non-Cancer Diseases)",
       subtitle = "Adjusted for Age, Sex, Education, Smoking & IPW | Ref: State 1 | BH-FDR: *<0.05, **<0.01, ***<0.001",
       x = "Adjusted Subdistribution HR / Cause-Specific HR (95% CI, Log Scale)", y = NULL, color = "Manifold State") +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 10.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
        plot.margin = margin(t = 12, r = 18, b = 10, l = 28))
ggsave(file.path(out_dir, "Panel_04_1_Incident_Diseases_Forest.pdf"),
       plot = fig_dis_forest, width = 18.0, height = 8.0, device = cairo_pdf)

# Cohort-specific 8-disease CIF / cumulative incidence figures
dis_order_8 <- c("Dementia / Memory Dis.", "Stroke", "Heart Disease", "Chronic Lung Disease",
                 "Psychiatric Disorder", "Diabetes", "Hypertension", "Arthritis")

for (cn in names(dis_cohorts)) {
  spec <- dis_cohorts[[cn]]
  df_c <- cif_all_df %>% dplyr::filter(Cohort == cn) %>% mutate(Disease = factor(Disease, levels = dis_order_8))
  p_co_8 <- ggplot(df_c, aes(x = time, y = estimate, color = State_Label)) +
    geom_step(linewidth = 0.95) +
    scale_color_manual(values = pub_state_colors) +
    scale_y_continuous(labels = percent_format(1)) +
    facet_wrap(~ Disease, nrow = 2, ncol = 4, scales = "free_y") +
    theme_minimal(base_size = 11) +
    labs(title = sprintf("%s: Cumulative Incidence Across 8 Non-Cancer Chronic Diseases", cn),
         subtitle = if (!spec$is_elsa) sprintf("IPW-weighted Aalen-Johansen CIF (competing mortality) | Truncated at %d years", spec$tmax)
         else sprintf("IPW-weighted cause-specific 1 - KM (ONS mortality truncated at 2012) | Truncated at %d years", spec$tmax),
         x = "Follow-up (Years)", y = "Cumulative Incidence Probability", color = "Manifold State") +
    theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 10.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 13))
  ggsave(file.path(out_dir, sprintf("Panel_04_2_CIF_All8Diseases_%s.pdf", spec$short)),
         plot = p_co_8, width = 15.5, height = 7.6, device = cairo_pdf)
}

# Cross-cohort 4 key diseases CIF panel
cif_key4_df <- cif_all_df %>%
  dplyr::filter(Cohort != "ELSA (UK)",
                Disease %in% c("Dementia / Memory Dis.", "Stroke", "Heart Disease", "Chronic Lung Disease")) %>%
  mutate(Cohort  = factor(Cohort, levels = c("SHARE (Europe)", "HRS (USA)", "CHARLS (China)")),
         Disease = factor(Disease, levels = c("Dementia / Memory Dis.", "Stroke", "Heart Disease", "Chronic Lung Disease")))

fig_cif_key4 <- ggplot(cif_key4_df, aes(x = time, y = estimate, color = State_Label)) +
  geom_step(linewidth = 0.9) +
  scale_color_manual(values = pub_state_colors) +
  scale_y_continuous(labels = percent_format(1)) +
  facet_grid(Disease ~ Cohort, scales = "free") +
  theme_minimal(base_size = 10.5) +
  labs(title = "IPW-Weighted Cumulative Incidence Functions (CIF) Accounting for Competing Mortality",
       x = "Follow-up (Years)", y = "Cumulative Incidence Probability", color = "Manifold State") +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 10),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        plot.title = element_text(face = "bold", hjust = 0.5, size = 13))
ggsave(file.path(out_dir, "Panel_04_2_CIF_KeyDiseases.pdf"),
       plot = fig_cif_key4, width = 13.5, height = 10.5, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 3. Fair Comparator Discrimination Across 5 Core Incident Chronic Diseases
# ------------------------------------------------------------------------------
cat("  [3/6] Benchmarking fair comparators across 5 core incident chronic diseases...\n")

cov_rhs  <- "Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked"
feat19_r <- paste(core_features, collapse = " + ")

dis_model_formulas <- list(
  "M1_Cov"            = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs)),
  "M2a_FI19"          = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs, "+ FI_19")),
  "M2b_Linear19"      = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs, "+", feat19_r)),
  "M2c_PCA_Kmeans"    = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs, "+ PC1 + PC2 + Kmeans_Cluster")),
  "M2d_Rockwood38"    = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs, "+ Rockwood_FI")),
  "M2e_RockwoodNoDis" = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs, "+ Rockwood_FI_NoDisease")),
  "M3_Manifold"       = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs, "+ State + Pseudotime_Norm")),
  "M5a_vs_FI19"       = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs, "+ FI_19 + State + Pseudotime_Norm")),
  "M5b_vs_Linear19"   = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs, "+", feat19_r, "+ State + Pseudotime_Norm")),
  "M5d_vs_Rock38"     = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs, "+ Rockwood_FI + State + Pseudotime_Norm")),
  "M5e_vs_RockNoDis"  = as.formula(paste("Surv(t_dis_j, event_bin) ~", cov_rhs, "+ Rockwood_FI_NoDisease + State + Pseudotime_Norm"))
)

dis_comp_pairs <- list(
  list(lbl = "Manifold added to FI19",             m0 = "M2a_FI19",          m1 = "M5a_vs_FI19"),
  list(lbl = "Manifold added to Linear19",         m0 = "M2b_Linear19",      m1 = "M5b_vs_Linear19"),
  list(lbl = "Manifold added to No-Disease FI",    m0 = "M2e_RockwoodNoDis", m1 = "M5e_vs_RockNoDis"),
  list(lbl = "Manifold added to 38-item Rockwood", m0 = "M2d_Rockwood38",    m1 = "M5d_vs_Rock38"),
  list(lbl = "Manifold alone vs FI19",             m0 = "M2a_FI19",          m1 = "M3_Manifold"),
  list(lbl = "Manifold alone vs Linear19",         m0 = "M2b_Linear19",      m1 = "M3_Manifold"),
  list(lbl = "Manifold alone vs PCA+Kmeans",       m0 = "M2c_PCA_Kmeans",    m1 = "M3_Manifold"),
  list(lbl = "Manifold alone vs No-Disease FI",    m0 = "M2e_RockwoodNoDis", m1 = "M3_Manifold")
)

dis_fair_c_table <- data.frame(); dis_fair_delta_table <- data.frame()

for (cn in names(dis_cohorts)) {
  spec <- dis_cohorts[[cn]]
  for (d_code in core_5_diseases) {
    d_lbl <- disease_dict[[d_code]]
    d_ar  <- prepare_disease_atrisk(spec$df, d_code, cutoff_yr = Inf)$data
    if (nrow(d_ar) < 300 || sum(d_ar$event_bin) < 40) next
    
    for (mn in names(dis_model_formulas)) {
      d_m   <- if (grepl("Rockwood38|Rock38", mn)) d_ar %>% dplyr::filter(!is.na(Rockwood_FI)) else
        if (grepl("RockwoodNoDis|RockNoDis", mn)) d_ar %>% dplyr::filter(!is.na(Rockwood_FI_NoDisease)) else d_ar
      fit_m <- tryCatch(coxph(dis_model_formulas[[mn]], data = d_m, weights = ipw_weight), error = function(e) NULL)
      if (is.null(fit_m)) next
      co <- concordance(Surv(d_m$t_dis_j, d_m$event_bin) ~ predict(fit_m, type = "lp"), weights = d_m$ipw_weight, reverse = TRUE)
      ce <- unname(co$concordance); cse <- sqrt(co$var)
      dis_fair_c_table <- bind_rows(dis_fair_c_table, data.frame(
        Cohort = cn, Disease = d_lbl, Model = mn, N = nrow(d_m), Events = sum(d_m$event_bin),
        C_Index = ce, C_Low = ce - 1.96 * cse, C_High = ce + 1.96 * cse, stringsAsFactors = FALSE
      ))
    }
    
    for (pr in dis_comp_pairs) {
      d_p <- if (grepl("Rockwood38|Rock38", pr$m0)) d_ar %>% dplyr::filter(!is.na(Rockwood_FI)) else
        if (grepl("RockwoodNoDis|RockNoDis", pr$m0)) d_ar %>% dplyr::filter(!is.na(Rockwood_FI_NoDisease)) else d_ar
      f0 <- tryCatch(coxph(dis_model_formulas[[pr$m0]], data = d_p, weights = ipw_weight), error = function(e) NULL)
      f1 <- tryCatch(coxph(dis_model_formulas[[pr$m1]], data = d_p, weights = ipw_weight), error = function(e) NULL)
      if (is.null(f0) || is.null(f1)) next
      cp <- concordance(Surv(d_p$t_dis_j, d_p$event_bin) ~ predict(f0, type = "lp") + predict(f1, type = "lp"),
                        weights = d_p$ipw_weight, reverse = TRUE)
      dc <- unname(cp$concordance[2] - cp$concordance[1])
      se <- sqrt(max(0, as.numeric(c(-1, 1) %*% cp$var %*% c(-1, 1))))
      dis_fair_delta_table <- bind_rows(dis_fair_delta_table, data.frame(
        Cohort = cn, Disease = d_lbl, Comparison = pr$lbl, N = nrow(d_p), Events = sum(d_p$event_bin),
        C0 = unname(cp$concordance[1]), C1 = unname(cp$concordance[2]),
        Delta_C = dc, CI_Low = dc - 1.96 * se, CI_High = dc + 1.96 * se,
        P_val = ifelse(se > 0, 2 * pnorm(-abs(dc / se)), NA_real_), stringsAsFactors = FALSE
      ))
    }
  }
}

# ------------------------------------------------------------------------------
# 4. True Leave-One-Domain-Out (LOO) Independent DDRTree Sensitivity Analysis
# ------------------------------------------------------------------------------
cat("  [4/6] Running true Leave-One-Domain-Out (LOO) independent DDRTree sensitivity...\n")

domain_drops <- list(
  "Drop_Grip (17 items)"      = c("lgrip", "rgrip"),
  "Drop_ADL (14 items)"       = c("dressa", "batha", "eata", "beda", "toilta"),
  "Drop_IADL (15 items)"      = c("medsa", "moneya", "shopa", "mealsa"),
  "Drop_Mobility (13 items)"  = c("chaira", "climsa", "lifta", "stoopa", "armsa", "dimea"),
  "Drop_Cognition (17 items)" = c("imrc", "dlrc")
)

set.seed(2026)
sh_loo_base    <- as.data.frame(surv_share_deriv) %>% sample_n(min(N_LOO_DDR, nrow(.)))
sh_state_probs <- cumsum(prop.table(table(surv_share_deriv$State)))
mort_eval_list <- list("SHARE (Full)" = surv_share_full, "HRS (USA)" = surv_hrs, "CHARLS (China)" = surv_charls)

loo_topo_summary <- data.frame(); loo_mort_summary <- data.frame()

for (dom_nm in names(domain_drops)) {
  keep_v    <- setdiff(core_features, domain_drops[[dom_nm]])
  clean_ids <- make.unique(sh_loo_base$Subject_ID)
  expr_m    <- t(as.matrix(sh_loo_base[, keep_v])); storage.mode(expr_m) <- "numeric"
  set.seed(2026)
  expr_m    <- expr_m + matrix(rnorm(length(expr_m), 0, 1e-4), nrow = nrow(expr_m), ncol = ncol(expr_m))
  colnames(expr_m) <- clean_ids
  
  pd  <- new("AnnotatedDataFrame", data = data.frame(Subject_ID = sh_loo_base$Subject_ID, row.names = clean_ids))
  fd  <- new("AnnotatedDataFrame", data = data.frame(gene_short_name = keep_v, row.names = keep_v))
  cds <- newCellDataSet(expr_m, phenoData = pd, featureData = fd, expressionFamily = VGAM::uninormal())
  set.seed(2026)
  cds <- reduceDimension(cds, max_components = 2, method = "DDRTree", norm_method = "none")
  
  d1_loo <- as.numeric(cds@reducedDimS[1, ]); d2_loo <- as.numeric(cds@reducedDimS[2, ])
  k_mat  <- t(cds@reducedDimK)
  cl_v   <- apply(cbind(d1_loo, d2_loo), 1, function(pt) which.min((k_mat[, 1] - pt[1])^2 + (k_mat[, 2] - pt[2])^2))
  mst_g  <- tryCatch(igraph::upgrade_graph(cds@minSpanningTree), error = function(e) cds@minSpanningTree)
  
  al_keep <- sh_loo_base[, keep_v, drop = FALSE]
  for (rv in intersect(reverse_vars, keep_v)) al_keep[[rv]] <- -1 * al_keep[[rv]]
  fi_keep <- rowMeans(al_keep, na.rm = TRUE)
  
  node_b <- tapply(fi_keep, cl_v, mean, na.rm = TRUE)
  loo_pt <- as.numeric(igraph::distances(mst_g, v = as.integer(names(node_b)[which.min(node_b)]))[1, cl_v])
  loo_pt[is.infinite(loo_pt)] <- NA_real_
  if (cor(loo_pt, fi_keep, method = "spearman", use = "complete.obs") < 0) loo_pt <- max(loo_pt, na.rm = TRUE) - loo_pt
  loo_pt_100 <- (loo_pt - min(loo_pt, na.rm = TRUE)) / (max(loo_pt, na.rm = TRUE) - min(loo_pt, na.rm = TRUE)) * 100
  
  pt_tb  <- loo_pt_100 + 1e-5 * as.numeric(scale(fi_keep))
  q_cuts <- quantile(pt_tb, probs = c(0, sh_state_probs), na.rm = TRUE)
  q_cuts[1] <- q_cuts[1] - 1e-3; q_cuts[length(q_cuts)] <- q_cuts[length(q_cuts)] + 1e-3
  loo_st <- factor(cut(pt_tb, breaks = unique(q_cuts), labels = FALSE, include.lowest = TRUE), levels = 1:4)
  
  set.seed(2026)
  idx_p <- sample.int(nrow(sh_loo_base), min(2500, nrow(sh_loo_base)))
  pr_t  <- vegan::protest(X = cbind(sh_loo_base$dim1[idx_p], sh_loo_base$dim2[idx_p]),
                          Y = cbind(d1_loo[idx_p], d2_loo[idx_p]), permutations = N_PROC_PERM)
  
  loo_topo_summary <- bind_rows(loo_topo_summary, data.frame(
    LOO_Scenario = dom_nm, N_Features = length(keep_v),
    Procrustes_r = round(pr_t$t0, 4), Procrustes_P = pr_t$signif,
    PT_Spearman_r = round(cor(loo_pt_100, sh_loo_base$Pseudotime_Norm, method = "spearman", use = "complete.obs"), 4),
    Weighted_Kappa = round(calc_weighted_kappa(loo_st, sh_loo_base$State, k = 4), 4),
    stringsAsFactors = FALSE
  ))
  
  rf_tr     <- sh_loo_base[, keep_v, drop = FALSE] %>% mutate(LOO_State = loo_st, LOO_PT = loo_pt_100) %>% dplyr::filter(!is.na(LOO_State), !is.na(LOO_PT))
  rf_loo_st <- ranger(as.formula(paste("LOO_State ~", paste(keep_v, collapse = "+"))), data = rf_tr, num.trees = 80, seed = 2026)
  rf_loo_pt <- ranger(as.formula(paste("LOO_PT ~",    paste(keep_v, collapse = "+"))), data = rf_tr, num.trees = 80, seed = 2026)
  
  for (cn in names(mort_eval_list)) {
    dm <- mort_eval_list[[cn]]
    dm$LOO_State <- relevel(factor(predictions(predict(rf_loo_st, data = dm)), levels = c("1", "2", "3", "4")), ref = "1")
    dm$LOO_PT    <- as.numeric(predictions(predict(rf_loo_pt, data = dm)))
    fit_st <- coxph(Surv(fup_j, death_status) ~ LOO_State + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked, data = dm, weights = ipw_weight)
    fit_m3 <- coxph(Surv(fup_j, death_status) ~ LOO_State + LOO_PT + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked, data = dm, weights = ipw_weight)
    c_val  <- unname(concordance(Surv(dm$fup_j, dm$death_status) ~ predict(fit_m3, type = "lp"), weights = dm$ipw_weight, reverse = TRUE)$concordance)
    td     <- broom::tidy(fit_st, exponentiate = TRUE, conf.int = TRUE) %>% dplyr::filter(grepl("^LOO_State", term))
    get_hr <- function(s) { r <- td %>% dplyr::filter(term == paste0("LOO_State", s)); if (nrow(r) == 0) "NA" else sprintf("%.2f (%.2f-%.2f)", r$estimate, r$conf.low, r$conf.high) }
    
    loo_mort_summary <- bind_rows(loo_mort_summary, data.frame(
      Cohort = cn, LOO_Scenario = dom_nm,
      State2_HR = get_hr("2"), State3_HR = get_hr("3"), State4_HR = get_hr("4"),
      M3_C_Index = round(c_val, 4), stringsAsFactors = FALSE
    ))
  }
  rm(cds, rf_loo_st, rf_loo_pt); gc(verbose = FALSE)
}

# Prepend full 19-item reference rows
for (cn in names(mort_eval_list)) {
  dm     <- mort_eval_list[[cn]]
  fit_st <- coxph(Surv(fup_j, death_status) ~ State + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked, data = dm, weights = ipw_weight)
  fit_m3 <- coxph(Surv(fup_j, death_status) ~ State + Pseudotime_Norm + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked, data = dm, weights = ipw_weight)
  c_val  <- unname(concordance(Surv(dm$fup_j, dm$death_status) ~ predict(fit_m3, type = "lp"), weights = dm$ipw_weight, reverse = TRUE)$concordance)
  td     <- broom::tidy(fit_st, exponentiate = TRUE, conf.int = TRUE) %>% dplyr::filter(grepl("^State", term))
  get_hr <- function(s) { r <- td %>% dplyr::filter(term == paste0("State", s)); sprintf("%.2f (%.2f-%.2f)", r$estimate, r$conf.low, r$conf.high) }
  loo_mort_summary <- bind_rows(
    data.frame(Cohort = cn, LOO_Scenario = "Full_19_Items (Reference)",
               State2_HR = get_hr("2"), State3_HR = get_hr("3"), State4_HR = get_hr("4"),
               M3_C_Index = round(c_val, 4), stringsAsFactors = FALSE),
    loo_mort_summary
  )
}
loo_mort_summary <- loo_mort_summary %>%
  arrange(match(Cohort, c("SHARE (Full)", "HRS (USA)", "CHARLS (China)")),
          match(LOO_Scenario, c("Full_19_Items (Reference)", names(domain_drops))))

# ------------------------------------------------------------------------------
# 5. Out-of-Sample SHARE <75 Years 3-Year Calibration & IPW Survival DCA
# ------------------------------------------------------------------------------
cat("  [5/6] Evaluating out-of-sample SHARE <75y 3-year calibration and IPW survival DCA...\n")

tr_u75 <- surv_share_deriv %>% dplyr::filter(Exact_Baseline_Age < 75, !is.na(Rockwood_FI))
te_u75 <- surv_share_ival  %>% dplyr::filter(Exact_Baseline_Age < 75, !is.na(Rockwood_FI))

dca_models_spec <- list(
  "Covariates Only"             = as.formula(paste("Surv(fup_j, death_status) ~", cov_rhs)),
  "6-item FI (Historical)"      = as.formula(paste("Surv(fup_j, death_status) ~", cov_rhs, "+ FI_6")),
  "19-item FI"                  = as.formula(paste("Surv(fup_j, death_status) ~", cov_rhs, "+ FI_19")),
  "38-item Rockwood FI"         = as.formula(paste("Surv(fup_j, death_status) ~", cov_rhs, "+ Rockwood_FI")),
  "Manifold Only"               = as.formula(paste("Surv(fup_j, death_status) ~", cov_rhs, "+ State + Pseudotime_Norm")),
  "38-item Rockwood + Manifold" = as.formula(paste("Surv(fup_j, death_status) ~", cov_rhs, "+ Rockwood_FI + State + Pseudotime_Norm"))
)

obs_3y_u75 <- 1 - summary(survfit(Surv(fup_j, death_status) ~ 1, data = te_u75, weights = ipw_weight), times = 3.0, extend = TRUE)$surv[1]
pred_3y_mat <- list(); u75_calib_stats <- data.frame()

for (mn in names(dca_models_spec)) {
  f_tr  <- coxph(dca_models_spec[[mn]], data = tr_u75, weights = ipw_weight)
  h0_3y <- calc_breslow_h0(tr_u75$fup_j, tr_u75$death_status, predict(f_tr, type = "lp"), tr_u75$ipw_weight, 3.0)
  lp_te <- as.numeric(predict(f_tr, newdata = te_u75, type = "lp"))
  p_3y  <- 1 - exp(-h0_3y * exp(lp_te))
  pred_3y_mat[[mn]] <- p_3y
  
  c_te   <- unname(concordance(Surv(te_u75$fup_j, te_u75$death_status) ~ lp_te, weights = te_u75$ipw_weight, reverse = TRUE)$concordance)
  sl_te  <- unname(coef(coxph(Surv(te_u75$fup_j, te_u75$death_status) ~ lp_te, data = te_u75, weights = ipw_weight))[1])
  exp_3y <- weighted.mean(p_3y, te_u75$ipw_weight, na.rm = TRUE)
  
  u75_calib_stats <- bind_rows(u75_calib_stats, data.frame(
    Model = mn, Train_N = nrow(tr_u75), Eval_N = nrow(te_u75), Eval_Deaths = sum(te_u75$death_status),
    C_Index_U75 = round(c_te, 4), Calib_Slope = round(sl_te, 3),
    Obs_3Y_Pct = round(obs_3y_u75 * 100, 2), Exp_3Y_Pct = round(exp_3y * 100, 2),
    OE_Ratio = round(obs_3y_u75 / exp_3y, 3), stringsAsFactors = FALSE
  ))
}

pt_grid <- seq(0.005, 0.12, by = 0.0025); w_tot <- sum(te_u75$ipw_weight)
calc_surv_dca_nb <- function(pred_vec, pt_vec) {
  sapply(pt_vec, function(pt) {
    idx <- which(pred_vec >= pt); if (length(idx) < 25) return(0)
    prop_pos <- sum(te_u75$ipw_weight[idx]) / w_tot
    risk_pos <- 1 - summary(survfit(Surv(fup_j, death_status) ~ 1, data = te_u75[idx, , drop = FALSE], weights = ipw_weight),
                            times = 3.0, extend = TRUE)$surv[1]
    if (is.na(risk_pos)) return(NA_real_)
    risk_pos * prop_pos - (1 - risk_pos) * prop_pos * (pt / (1 - pt))
  })
}

dca_curves_df <- bind_rows(
  data.frame(Threshold = pt_grid, Model = "Treat All",  Net_Benefit = obs_3y_u75 - (1 - obs_3y_u75) * (pt_grid / (1 - pt_grid))),
  data.frame(Threshold = pt_grid, Model = "Treat None", Net_Benefit = 0),
  bind_rows(lapply(names(pred_3y_mat), function(mn) data.frame(Threshold = pt_grid, Model = mn, Net_Benefit = calc_surv_dca_nb(pred_3y_mat[[mn]], pt_grid))))
)

dca_key_table <- dca_curves_df %>%
  dplyr::filter(round(Threshold, 4) %in% c(0.01, 0.02, 0.03, 0.05, 0.075, 0.10)) %>%
  mutate(Thr_Pct = sprintf("%.1f%%", Threshold * 100), NB_per1000 = round(Net_Benefit * 1000, 2)) %>%
  dplyr::select(Model, Thr_Pct, NB_per1000) %>% pivot_wider(names_from = Thr_Pct, values_from = NB_per1000)

cal_u75_df <- bind_rows(lapply(c("19-item FI", "38-item Rockwood FI", "Manifold Only", "38-item Rockwood + Manifold"), function(mn) {
  d_tmp <- te_u75 %>% mutate(p3 = pred_3y_mat[[mn]], dec = ntile(p3, 10))
  bind_rows(lapply(1:10, function(dd) {
    sd <- d_tmp %>% dplyr::filter(dec == dd)
    data.frame(Model = mn, Decile = dd, Predicted = weighted.mean(sd$p3, sd$ipw_weight, na.rm = TRUE),
               Observed = 1 - summary(survfit(Surv(fup_j, death_status) ~ 1, data = sd, weights = ipw_weight), times = 3.0, extend = TRUE)$surv[1])
  }))
}))

u75_cols <- c("Treat All" = "grey65", "Treat None" = "black", "Covariates Only" = "#888888",
              "6-item FI (Historical)" = "#AA4499", "19-item FI" = "#44AA99",
              "38-item Rockwood FI" = "#332288", "Manifold Only" = "#C99700", "38-item Rockwood + Manifold" = "#CC3311")
lim_u75  <- ceiling(max(c(cal_u75_df$Predicted, cal_u75_df$Observed), na.rm = TRUE) * 100) / 100 + 0.01

p_u75_cal <- ggplot(cal_u75_df, aes(x = Predicted, y = Observed, color = Model)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_point(size = 2.0) + geom_line(linewidth = 0.85) +
  scale_color_manual(values = u75_cols, guide = "none") +
  scale_x_continuous(labels = percent_format(1), limits = c(0, lim_u75)) +
  scale_y_continuous(labels = percent_format(1), limits = c(0, lim_u75)) +
  coord_fixed(ratio = 1) + theme_minimal(base_size = 11) +
  labs(title = "A. 3-Year Mortality Calibration (SHARE <75 Internal Val)",
       subtitle = sprintf("N = %s | Observed 3-year risk = %.2f%%", format(nrow(te_u75), big.mark = ","), obs_3y_u75 * 100),
       x = "Predicted 3-Year Mortality", y = "Observed 3-Year Mortality") +
  theme(plot.title = element_text(face = "bold", size = 11.5), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))

p_u75_dca <- ggplot(dca_curves_df, aes(x = Threshold, y = Net_Benefit, color = Model, linetype = Model)) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = u75_cols) +
  scale_linetype_manual(values = c("Treat All" = "dashed", "Treat None" = "dotted", "Covariates Only" = "dotdash",
                                   "6-item FI (Historical)" = "longdash", "19-item FI" = "solid",
                                   "38-item Rockwood FI" = "solid", "Manifold Only" = "solid", "38-item Rockwood + Manifold" = "solid")) +
  scale_x_continuous(labels = percent_format(1), limits = c(0.005, 0.12)) +
  coord_cartesian(ylim = c(-0.002, max(obs_3y_u75 * 1.05, 0.032))) +
  theme_minimal(base_size = 11) +
  labs(title = "B. IPW-Weighted 3-Year Survival Decision Curve Analysis (SHARE <75)",
       subtitle = "Out-of-sample evaluation (Derivation -> Internal Validation)",
       x = "Risk Threshold Probability", y = "Net Benefit", color = NULL, linetype = NULL) +
  theme(plot.title = element_text(face = "bold", size = 11.5), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)) +
  guides(color = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2))

fig_u75 <- (p_u75_cal | p_u75_dca) + plot_layout(widths = c(1, 1.25), guides = "collect") & theme(legend.position = "bottom")
ggsave(file.path(out_dir, "Panel_04_3_SHARE_Under75_Calib_DCA.pdf"),
       plot = fig_u75, width = 14.5, height = 5.9, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 6. 97% HDR Density-Masked 2D Risk Topography & Spatial Multimorbidity Heatmap
# ------------------------------------------------------------------------------
cat("  [6/6] Rendering 97% HDR masked 2D mortality topography and spatial multimorbidity heatmap...\n")

topo_audit_table <- data.frame(); topo_panels <- list()

for (cn in c("SHARE (Full)", "HRS (USA)", "CHARLS (China)")) {
  dm     <- mort_eval_list[[cn]]
  fit_tp <- coxph(Surv(true_followup_years, death_status) ~
                    splines::ns(dim1, df = 4) * splines::ns(dim2, df = 4) +
                    Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked,
                  data = dm, weights = ipw_weight)
  
  rx <- quantile(dm$dim1, probs = c(0.005, 0.995), na.rm = TRUE)
  ry <- quantile(dm$dim2, probs = c(0.005, 0.995), na.rm = TRUE)
  
  kde       <- MASS::kde2d(dm$dim1, dm$dim2, n = 140, lims = c(rx[1], rx[2], ry[1], ry[2]))
  z_sorted  <- sort(as.vector(kde$z), decreasing = TRUE)
  hdr97_cut <- z_sorted[which(cumsum(z_sorted) / sum(z_sorted) >= 0.97)[1]]
  
  nb_c <- 32
  bx <- seq(rx[1], rx[2], length.out = nb_c + 1); by <- seq(ry[1], ry[2], length.out = nb_c + 1)
  ix_obs <- findInterval(dm$dim1, bx, rightmost.closed = TRUE)
  iy_obs <- findInterval(dm$dim2, by, rightmost.closed = TRUE)
  ok_obs <- ix_obs >= 1 & ix_obs <= nb_c & iy_obs >= 1 & iy_obs <= nb_c
  cnt_mat <- matrix(0L, nrow = nb_c, ncol = nb_c)
  tab_xy  <- table(ix_obs[ok_obs], iy_obs[ok_obs])
  for (r_n in rownames(tab_xy)) for (c_n in colnames(tab_xy)) cnt_mat[as.integer(r_n), as.integer(c_n)] <- tab_xy[r_n, c_n]
  
  grid_df           <- expand.grid(dim1 = kde$x, dim2 = kde$y)
  grid_df$kde_z     <- as.vector(kde$z)
  grid_df$local_n   <- cnt_mat[cbind(pmin(pmax(findInterval(grid_df$dim1, bx, rightmost.closed = TRUE), 1L), nb_c),
                                     pmin(pmax(findInterval(grid_df$dim2, by, rightmost.closed = TRUE), 1L), nb_c))]
  grid_df$keep_mask <- (grid_df$kde_z >= hdr97_cut) & (grid_df$local_n >= 5L)
  
  s1_d    <- dm %>% dplyr::filter(State == "1")
  ref_row <- data.frame(dim1 = median(s1_d$dim1, na.rm = TRUE), dim2 = median(s1_d$dim2, na.rm = TRUE),
                        Exact_Baseline_Age = median(dm$Exact_Baseline_Age, na.rm = TRUE),
                        Sex_Female = 0L, Edu_Higher = 0L, Ever_Smoked = 0L)
  lp_ref  <- as.numeric(predict(fit_tp, newdata = ref_row, type = "lp"))
  
  grid_df$HR <- NA_real_
  ok_m <- which(grid_df$keep_mask)
  pred_in <- grid_df[ok_m, c("dim1", "dim2"), drop = FALSE] %>%
    mutate(Exact_Baseline_Age = ref_row$Exact_Baseline_Age, Sex_Female = 0L, Edu_Higher = 0L, Ever_Smoked = 0L)
  grid_df$HR[ok_m] <- exp(as.numeric(predict(fit_tp, newdata = pred_in, type = "lp")) - lp_ref)
  hr_valid <- grid_df$HR[ok_m]
  
  topo_audit_table <- bind_rows(topo_audit_table, data.frame(
    Cohort = cn, Unmasked_Pct = round(mean(grid_df$keep_mask) * 100, 1),
    HR_Min = round(min(hr_valid, na.rm = TRUE), 3), HR_Median = round(median(hr_valid, na.rm = TRUE), 3),
    HR_P95 = round(quantile(hr_valid, 0.95, na.rm = TRUE), 3), HR_Max = round(max(hr_valid, na.rm = TRUE), 3),
    stringsAsFactors = FALSE
  ))
  
  cent_df <- dm %>% group_by(State) %>%
    summarise(dim1 = median(dim1, na.rm = TRUE), dim2 = median(dim2, na.rm = TRUE), .groups = "drop") %>%
    mutate(Label = paste0("S", State))
  
  topo_panels[[cn]] <- ggplot(grid_df, aes(x = dim1, y = dim2, fill = HR)) +
    geom_raster(interpolate = FALSE) +
    geom_contour(aes(z = log2(HR)), color = "white", alpha = 0.45, linewidth = 0.35, bins = 7, na.rm = TRUE) +
    geom_label(data = cent_df, aes(x = dim1, y = dim2, label = Label), inherit.aes = FALSE,
               fill = "white", color = "black", alpha = 0.88, fontface = "bold", size = 3.2) +
    scale_fill_viridis_c(option = "inferno", trans = "log2", limits = c(0.6, 5.5), oob = scales::squish,
                         breaks = c(0.75, 1, 1.5, 2, 3, 5), na.value = "transparent", name = "Adjusted HR\n(Ref: State 1)") +
    theme_minimal(base_size = 11) +
    labs(title = cn, subtitle = sprintf("97%% HDR Masked HR Range: %.2f-%.2f", min(hr_valid), max(hr_valid)),
         x = "DDRTree Component 1", y = if (cn == "SHARE (Full)") "DDRTree Component 2" else NULL) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
          panel.grid = element_blank())
}

fig_topo <- (topo_panels[[1]] | topo_panels[[2]] | topo_panels[[3]]) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Density-Masked 2D Mortality Risk Topography Across Frailty Manifold Space",
                  subtitle = "IPW-weighted natural spline Cox surface masked to 97% highest-density region & local n >= 5",
                  theme = theme(plot.title = element_text(size = 13.5, face = "bold", hjust = 0.5))) &
  theme(legend.position = "right")
ggsave(file.path(out_dir, "Panel_04_4_Masked_2D_Risk_Topography.pdf"),
       plot = fig_topo, width = 15.8, height = 5.3, device = cairo_pdf)

# Refreshed spatial multimorbidity profile across 8 non-cancer chronic diseases
v7_spatial_table <- data.frame()
for (cn in names(dis_cohorts)) {
  spec <- dis_cohorts[[cn]]; df_c <- spec$df
  for (st in c("1", "2", "3", "4")) {
    ds <- df_c %>% dplyr::filter(as.character(State) == st)
    v7_spatial_table <- bind_rows(v7_spatial_table, data.frame(
      Cohort = cn, State = paste0("State ", st), Metric_Type = "All-Cause Mortality", Disease = "All-Cause Death",
      N_State = nrow(ds), Baseline_Prev_Pct = NA_real_,
      Incident_IR_1000PY = if (spec$is_elsa) NA_real_ else
        round(sum(ds$death_status * ds$ipw_weight, na.rm = TRUE) / sum(ds$true_followup_years * ds$ipw_weight, na.rm = TRUE) * 1000, 2),
      stringsAsFactors = FALSE
    ))
  }
  for (d_code in names(disease_dict)) {
    d_lbl <- disease_dict[[d_code]]; b_col <- paste0("base_", d_code)
    d_ar  <- prepare_disease_atrisk(df_c, d_code, cutoff_yr = Inf)$data
    for (st in c("1", "2", "3", "4")) {
      ds_all <- df_c %>% dplyr::filter(as.character(State) == st, !is.na(.data[[b_col]]))
      ds_ar  <- d_ar %>% dplyr::filter(as.character(State) == st)
      v7_spatial_table <- bind_rows(v7_spatial_table, data.frame(
        Cohort = cn, State = paste0("State ", st), Metric_Type = "Chronic Disease", Disease = d_lbl,
        N_State = nrow(ds_all),
        Baseline_Prev_Pct  = if (nrow(ds_all) > 0) round(weighted.mean(ds_all[[b_col]], ds_all$ipw_weight, na.rm = TRUE) * 100, 1) else NA_real_,
        Incident_IR_1000PY = if (nrow(ds_ar) > 0) round(sum(ds_ar$event_bin * ds_ar$ipw_weight, na.rm = TRUE) /
                                                          sum(ds_ar$t_dis_yr * ds_ar$ipw_weight, na.rm = TRUE) * 1000, 2) else NA_real_,
        stringsAsFactors = FALSE
      ))
    }
  }
}

v7_hm_df <- v7_spatial_table %>%
  dplyr::filter(Metric_Type == "Chronic Disease") %>%
  group_by(Cohort, Disease) %>% mutate(Row_Z = as.numeric(scale(Baseline_Prev_Pct))) %>% ungroup() %>%
  mutate(Cohort  = factor(Cohort, levels = c("SHARE (Europe)", "HRS (USA)", "CHARLS (China)", "ELSA (UK)")),
         Disease = factor(Disease, levels = rev(unname(disease_dict))), State_S = gsub("State ", "S", State))

fig_v7 <- ggplot(v7_hm_df, aes(x = State_S, y = Disease, fill = Row_Z)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f%%", Baseline_Prev_Pct)), size = 2.9, fontface = "bold") +
  scale_fill_gradient2(low = "#332288", mid = "white", high = "#CC3311", midpoint = 0,
                       limits = c(-1.6, 1.6), oob = scales::squish, name = "Within-Disease\nRow Z-score") +
  facet_wrap(~ Cohort, nrow = 1) + theme_minimal(base_size = 11) +
  labs(title = "Refreshed Spatial Multimorbidity Profile Across Aligned Manifold States (8 Chronic Diseases)",
       subtitle = "Cell labels show IPW-weighted baseline prevalence (%) across all four international cohorts",
       x = "Manifold State", y = NULL) +
  theme(strip.text = element_text(face = "bold", size = 10.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        panel.grid = element_blank(), plot.title = element_text(face = "bold", hjust = 0.5, size = 13))
ggsave(file.path(out_dir, "Panel_04_5_Spatial_Disease_Heatmap.pdf"),
       plot = fig_v7, width = 14.5, height = 5.8, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 7. Save Assets & Export CSV Tables
# ------------------------------------------------------------------------------
save(
  surv_elsa, atrisk_detail_table, disease_hr_table, cif_all_df,
  dis_fair_c_table, dis_fair_delta_table,
  loo_topo_summary, loo_mort_summary,
  u75_calib_stats, dca_curves_df, dca_key_table,
  topo_audit_table, v7_spatial_table,
  file = file.path(out_dir, "Phase3A_2_ChronicDis_LOO_DCA_Assets.RData")
)

write.csv(atrisk_detail_table,  file.path(out_dir, "Table_04_1_Disease_AtRisk_Detail.csv"),                 row.names = FALSE)
write.csv(disease_hr_table,     file.path(out_dir, "Table_04_2_Incident_Diseases_FG_and_ELSA.csv"),         row.names = FALSE)
write.csv(dis_fair_c_table,     file.path(out_dir, "Table_04_3_Core5Diseases_FairComparators_C.csv"),       row.names = FALSE)
write.csv(dis_fair_delta_table, file.path(out_dir, "Table_04_4_Core5Diseases_FairComparators_DeltaC.csv"),  row.names = FALSE)
write.csv(loo_topo_summary,     file.path(out_dir, "Table_04_5_LOO_Topology_Sensitivity.csv"),              row.names = FALSE)
write.csv(loo_mort_summary,     file.path(out_dir, "Table_04_6_LOO_Mortality_Sensitivity.csv"),             row.names = FALSE)
write.csv(u75_calib_stats,      file.path(out_dir, "Table_04_7_SHARE_Under75_3Y_Calibration.csv"),          row.names = FALSE)
write.csv(dca_key_table,        file.path(out_dir, "Table_04_8_SHARE_Under75_3Y_DCA_NetBenefit.csv"),       row.names = FALSE)
write.csv(topo_audit_table,     file.path(out_dir, "Table_04_9_Masked_2D_Topography_Audit.csv"),            row.names = FALSE)
write.csv(v7_spatial_table,     file.path(out_dir, "Table_04_10_Spatial_Disease_Profile.csv"),              row.names = FALSE)

cat("[Script 04] Completed successfully. All assets saved to results/04_competing_risks_loo_dca/.\n")