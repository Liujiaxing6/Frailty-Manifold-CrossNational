# ==============================================================================
# Script 07: Upgraded Cross-Lagged Panel Networks (CLPN with BH-FDR & CS
#            Stability) and Four-Cohort Three-Wave Stationary RI-CLPM
#
# Inputs (from Scripts 01, 06 and ./data/):
#   - ./results/01_harmonization/Stage0_Revision_Assets.RData
#   - ./results/06_longitudinal_msm_mediation/Phase4A_Longitudinal_Assets.RData
#   - ./data/share.RData, hrs.RData, charls.RData, elsa.RData
#
# Outputs (written to ./results/07_clpn_riclpm_networks/):
#   - Phase4B_CLPN_RICLPM_Assets.RData
#   - 9 summary CSV tables & 3 publication-grade PDF figures
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(haven)
  library(broom)
  library(lavaan)
  library(patchwork)
  library(scales)
})

data_dir <- "data"
dir_01   <- file.path("results", "01_harmonization")
dir_06   <- file.path("results", "06_longitudinal_msm_mediation")
out_dir  <- file.path("results", "07_clpn_riclpm_networks")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Bootstrap parameters for CLPN CS(cor=0.7) stability & edge CIs
CS_DROP_GRID <- seq(0.05, 0.75, by = 0.05)
N_CS_REPS    <- 40     # Subsamples per case-dropping proportion
N_EDGE_BOOT  <- 100    # Nonparametric bootstrap replicates for edge/node 95% CIs

core_features <- c(
  "lgrip", "rgrip", "dressa", "batha", "eata", "beda", "toilta",
  "medsa", "moneya", "shopa", "mealsa", "chaira", "climsa",
  "lifta", "stoopa", "armsa", "dimea", "imrc", "dlrc"
)
reverse_vars <- c("lgrip", "rgrip", "imrc", "dlrc")
zap_num      <- function(x) suppressWarnings(as.numeric(haven::zap_labels(x)))

node_meta <- data.frame(
  Feature = core_features,
  Clean_Name = c(
    "L-Grip", "R-Grip", "Dressing", "Bathing", "Eating", "Bed Transfer", "Toileting",
    "Medications", "Finances", "Shopping", "Meals", "Chair Rise", "Stairs",
    "Lifting", "Stooping", "Arms Reach", "Fine Motor", "Imm. Recall", "Del. Recall"
  ),
  Domain = c(
    "Grip Strength", "Grip Strength",
    "Basic ADL", "Basic ADL", "Basic ADL", "Basic ADL", "Basic ADL",
    "IADL", "IADL", "IADL", "IADL",
    "Mobility", "Mobility", "Mobility", "Mobility", "Mobility", "Mobility",
    "Cognition", "Cognition"
  ),
  stringsAsFactors = FALSE
)

cat("[Script 07] Loading upstream assets from Scripts 01, 06 and raw cohorts...\n")
load(file.path(dir_01, "Stage0_Revision_Assets.RData"))
load(file.path(dir_06, "Phase4A_Longitudinal_Assets.RData"))
for (f_raw in c("share.RData", "hrs.RData", "charls.RData", "elsa.RData")) {
  load(file.path(data_dir, f_raw))
}

cohort_raw_cfg <- list(
  SHARE  = list(raw = share,  id = "mergeid",  label = "SHARE (Europe)"),
  HRS    = list(raw = hrs,    id = "hhidpn",   label = "HRS (USA)"),
  CHARLS = list(raw = charls, id = "ID",       label = "CHARLS (China)"),
  ELSA   = list(raw = elsa,   id = "idauniqc", label = "ELSA (UK)")
)

# ------------------------------------------------------------------------------
# 1. Upgraded 16-Network CLPN (BH-FDR < 0.05 & CS(cor=0.7) Stability Audit)
# ------------------------------------------------------------------------------
cat("  [1/3] Fitting 16 state-specific CLPNs with BH-FDR and CS(cor=0.7) stability...\n")

# Fast vectorized weighted OLS solver for 19 simultaneous T1 outcomes
fit_clpn_matrix_fast <- function(X_t0, Y_t1, cov_mat, w_vec) {
  X_des <- cbind(Intercept = 1, X_t0, cov_mat)
  fit   <- lm.wfit(x = X_des, y = Y_t1, w = w_vec)
  B     <- fit$coefficients[2:(ncol(X_t0) + 1), , drop = FALSE]
  B[is.na(B)] <- 0
  diag(B) <- 0
  list(
    B     = B,
    outEI = rowSums(B * (B > 0)),
    inEI  = colSums(B * (B > 0))
  )
}

compute_cs_stability <- function(X_t0, Y_t1, cov_mat, w_vec, orig_out, orig_in,
                                 drop_grid = CS_DROP_GRID, n_reps = N_CS_REPS) {
  n <- nrow(X_t0)
  if (n < 100 || sd(orig_out) == 0) return(c(cs_out = 0, cs_in = 0))
  
  cs_out <- 0; cs_in <- 0
  for (dp in drop_grid) {
    m <- max(50L, floor(n * (1 - dp)))
    cor_out <- numeric(n_reps); cor_in <- numeric(n_reps)
    for (r in seq_len(n_reps)) {
      set.seed(70000 + round(dp * 1000) * 100 + r)
      idx <- sample.int(n, m, replace = FALSE)
      res <- tryCatch(
        fit_clpn_matrix_fast(X_t0[idx, , drop = FALSE], Y_t1[idx, , drop = FALSE],
                             cov_mat[idx, , drop = FALSE], w_vec[idx]),
        error = function(e) NULL
      )
      if (!is.null(res)) {
        cor_out[r] <- suppressWarnings(cor(orig_out, res$outEI, use = "complete.obs"))
        cor_in[r]  <- suppressWarnings(cor(orig_in,  res$inEI,  use = "complete.obs"))
      } else {
        cor_out[r] <- NA_real_; cor_in[r] <- NA_real_
      }
    }
    if (mean(cor_out >= 0.70, na.rm = TRUE) >= 0.95) cs_out <- dp
    if (mean(cor_in  >= 0.70, na.rm = TRUE) >= 0.95) cs_in  <- dp
  }
  c(cs_out = round(cs_out, 2), cs_in = round(cs_in, 2))
}

clpn_audit_table      <- data.frame()
clpn_all_edges_table  <- data.frame()
clpn_centrality_table <- data.frame()

for (nm in names(cohort_raw_cfg)) {
  cfg <- cohort_raw_cfg[[nm]]
  cat(sprintf("    Processing CLPN networks [%s]...\n", cfg$label))
  
  t0_pair <- t0_master_all[[nm]] %>%
    dplyr::filter(!is.na(State_T0), !is.na(State_T1), !is.na(base_wave), !is.na(t1_wave_exact),
                  !is.na(t0_to_t1_pheno_years), t0_to_t1_pheno_years > 0, !is.na(Exact_Baseline_Age)) %>%
    dplyr::select(Subject_ID, State_T0, base_wave, t1_wave_exact,
                  Exact_Baseline_Age, Sex_Female, t0_to_t1_pheno_years, ipw_weight)
  
  raw_df <- cfg$raw
  raw_df$Subject_ID <- as.character(raw_df[[cfg$id]])
  raw_df$wave_num   <- zap_num(raw_df$wave)
  raw_sub <- raw_df %>%
    dplyr::filter(Subject_ID %in% t0_pair$Subject_ID) %>%
    dplyr::select(Subject_ID, wave_num, all_of(core_features)) %>%
    dplyr::mutate(across(all_of(core_features), zap_num))
  
  t0_feat <- raw_sub %>%
    dplyr::inner_join(t0_pair %>% dplyr::select(Subject_ID, base_wave),
                      by = c("Subject_ID" = "Subject_ID", "wave_num" = "base_wave")) %>%
    dplyr::group_by(Subject_ID) %>% dplyr::slice(1) %>% dplyr::ungroup() %>%
    dplyr::select(Subject_ID, all_of(core_features))
  colnames(t0_feat)[-1] <- paste0(core_features, "_T0")
  
  t1_feat <- raw_sub %>%
    dplyr::inner_join(t0_pair %>% dplyr::select(Subject_ID, t1_wave_exact),
                      by = c("Subject_ID" = "Subject_ID", "wave_num" = "t1_wave_exact")) %>%
    dplyr::group_by(Subject_ID) %>% dplyr::slice(1) %>% dplyr::ungroup() %>%
    dplyr::select(Subject_ID, all_of(core_features))
  colnames(t1_feat)[-1] <- paste0(core_features, "_T1")
  
  pair_full <- t0_pair %>%
    dplyr::inner_join(t0_feat, by = "Subject_ID") %>%
    dplyr::inner_join(t1_feat, by = "Subject_ID")
  
  for (st in c("1", "2", "3", "4")) {
    ds <- pair_full %>% dplyr::filter(as.character(State_T0) == st)
    if (nrow(ds) < 100) next
    
    # Reverse protective items so higher = greater deficit; median-impute sporadic NAs and Z-standardize
    X_t0 <- as.matrix(ds[, paste0(core_features, "_T0"), drop = FALSE])
    Y_t1 <- as.matrix(ds[, paste0(core_features, "_T1"), drop = FALSE])
    colnames(X_t0) <- core_features; colnames(Y_t1) <- core_features
    
    for (rv in reverse_vars) {
      X_t0[, rv] <- -1 * X_t0[, rv]
      Y_t1[, rv] <- -1 * Y_t1[, rv]
    }
    for (j in seq_along(core_features)) {
      mx <- median(X_t0[, j], na.rm = TRUE); if (is.na(mx)) mx <- 0
      my <- median(Y_t1[, j], na.rm = TRUE); if (is.na(my)) my <- 0
      X_t0[is.na(X_t0[, j]), j] <- mx
      Y_t1[is.na(Y_t1[, j]), j] <- my
      sx <- sd(X_t0[, j]); sy <- sd(Y_t1[, j])
      X_t0[, j] <- if (!is.na(sx) && sx > 0) (X_t0[, j] - mean(X_t0[, j])) / sx else 0
      Y_t1[, j] <- if (!is.na(sy) && sy > 0) (Y_t1[, j] - mean(Y_t1[, j])) / sy else 0
    }
    
    cov_mat <- cbind(
      Age_Z = as.numeric(scale(ds$Exact_Baseline_Age)),
      Sex_F = as.numeric(ds$Sex_Female),
      Dt_Z  = if (sd(ds$t0_to_t1_pheno_years, na.rm = TRUE) > 0) as.numeric(scale(ds$t0_to_t1_pheno_years)) else rep(0, nrow(ds))
    )
    cov_mat[is.na(cov_mat)] <- 0
    w_norm <- ds$ipw_weight / mean(ds$ipw_weight, na.rm = TRUE)
    
    # Full-sample weighted regressions with exact SE and P-values
    df_reg  <- as.data.frame(cbind(X_t0, cov_mat))
    rhs_str <- paste(c(core_features, "Age_Z", "Sex_F", "Dt_Z"), collapse = " + ")
    edge_rows <- list()
    
    for (tgt in core_features) {
      df_reg$Y_Target <- Y_t1[, tgt]
      fit_m <- lm(as.formula(paste("Y_Target ~", rhs_str)), data = df_reg, weights = w_norm)
      sm    <- summary(fit_m)$coefficients
      for (src in core_features) {
        if (src == tgt || !(src %in% rownames(sm))) next
        edge_rows[[length(edge_rows) + 1L]] <- data.frame(
          Cohort = cfg$label, State = paste0("State ", st),
          From = src, To = tgt,
          Beta = unname(sm[src, 1]), SE = unname(sm[src, 2]), P_val = unname(sm[src, 4]),
          stringsAsFactors = FALSE
        )
      }
    }
    
    ed_df <- dplyr::bind_rows(edge_rows) %>%
      dplyr::mutate(
        Q_FDR   = p.adjust(P_val, method = "BH"),
        Sig_FDR = (Q_FDR < 0.05)
      )
    
    # Nonparametric bootstrap 95% CIs for edges and OutEI / InEI
    n_s <- nrow(X_t0)
    boot_out <- matrix(NA_real_, nrow = N_EDGE_BOOT, ncol = length(core_features), dimnames = list(NULL, core_features))
    boot_in  <- matrix(NA_real_, nrow = N_EDGE_BOOT, ncol = length(core_features), dimnames = list(NULL, core_features))
    boot_B   <- array(NA_real_, dim = c(length(core_features), length(core_features), N_EDGE_BOOT),
                      dimnames = list(core_features, core_features, NULL))
    
    for (b in seq_len(N_EDGE_BOOT)) {
      set.seed(88000 + b)
      ib <- sample.int(n_s, n_s, replace = TRUE)
      rb <- fit_clpn_matrix_fast(X_t0[ib, , drop = FALSE], Y_t1[ib, , drop = FALSE],
                                 cov_mat[ib, , drop = FALSE], w_norm[ib])
      boot_B[, , b] <- rb$B
      boot_out[b, ] <- rb$outEI
      boot_in[b, ]  <- rb$inEI
    }
    
    ed_df$Boot_LO <- mapply(function(f, t) quantile(boot_B[f, t, ], 0.025, na.rm = TRUE, names = FALSE), ed_df$From, ed_df$To)
    ed_df$Boot_HI <- mapply(function(f, t) quantile(boot_B[f, t, ], 0.975, na.rm = TRUE, names = FALSE), ed_df$From, ed_df$To)
    clpn_all_edges_table <- dplyr::bind_rows(clpn_all_edges_table, ed_df)
    
    # BH-FDR filtered OutEI / InEI and full-matrix OutEI / InEI for CS(cor=0.7) stability
    orig_fast <- fit_clpn_matrix_fast(X_t0, Y_t1, cov_mat, w_norm)
    cs_vals   <- compute_cs_stability(X_t0, Y_t1, cov_mat, w_norm, orig_fast$outEI, orig_fast$inEI)
    
    out_fdr <- ed_df %>% dplyr::filter(Sig_FDR, Beta > 0) %>% dplyr::group_by(Feature = From) %>%
      dplyr::summarise(OutEI_FDR = sum(Beta), .groups = "drop")
    in_fdr  <- ed_df %>% dplyr::filter(Sig_FDR, Beta > 0) %>% dplyr::group_by(Feature = To) %>%
      dplyr::summarise(InEI_FDR  = sum(Beta), .groups = "drop")
    
    cent_df <- node_meta %>%
      dplyr::left_join(out_fdr, by = "Feature") %>%
      dplyr::left_join(in_fdr,  by = "Feature") %>%
      dplyr::mutate(
        Cohort     = cfg$label,
        State      = paste0("State ", st),
        OutEI_FDR  = ifelse(is.na(OutEI_FDR), 0, OutEI_FDR),
        InEI_FDR   = ifelse(is.na(InEI_FDR),  0, InEI_FDR),
        OutEI_Full = orig_fast$outEI[Feature],
        OutEI_LO   = apply(boot_out[, Feature, drop = FALSE], 2, quantile, probs = 0.025, na.rm = TRUE),
        OutEI_HI   = apply(boot_out[, Feature, drop = FALSE], 2, quantile, probs = 0.975, na.rm = TRUE),
        InEI_LO    = apply(boot_in[,  Feature, drop = FALSE], 2, quantile, probs = 0.025, na.rm = TRUE),
        InEI_HI    = apply(boot_in[,  Feature, drop = FALSE], 2, quantile, probs = 0.975, na.rm = TRUE)
      )
    clpn_centrality_table <- dplyr::bind_rows(clpn_centrality_table, cent_df)
    
    clpn_audit_table <- dplyr::bind_rows(clpn_audit_table, data.frame(
      Cohort          = cfg$label,
      State           = paste0("State ", st),
      N_Paired        = n_s,
      Med_Interval_Yr = round(median(ds$t0_to_t1_pheno_years, na.rm = TRUE), 2),
      Sig_FDR_Pos     = sum(ed_df$Sig_FDR & ed_df$Beta > 0),
      Sig_FDR_Neg     = sum(ed_df$Sig_FDR & ed_df$Beta < 0),
      CS_OutEI_07     = unname(cs_vals["cs_out"]),
      CS_InEI_07      = unname(cs_vals["cs_in"]),
      stringsAsFactors = FALSE
    ))
  }
}

# Replicated hubs (>=3 cohorts with BH-FDR positive OutEI) & substantive edges
clpn_consistent_hubs <- clpn_centrality_table %>%
  dplyr::filter(OutEI_FDR > 0) %>%
  dplyr::group_by(State, Feature, Clean_Name, Domain) %>%
  dplyr::summarise(
    N_Cohorts_Sig = n_distinct(Cohort),
    Mean_OutEI_FDR = round(mean(OutEI_FDR), 3),
    Min_OutEI_FDR  = round(min(OutEI_FDR), 3),
    Max_OutEI_FDR  = round(max(OutEI_FDR), 3),
    Cohorts_List   = paste(sort(unique(gsub(" \\(.*\\)", "", Cohort))), collapse = ", "),
    .groups = "drop"
  ) %>%
  dplyr::filter(N_Cohorts_Sig >= 3) %>%
  dplyr::arrange(State, desc(N_Cohorts_Sig), desc(Mean_OutEI_FDR))

synonymous_pairs <- c("lgrip->rgrip", "rgrip->lgrip", "imrc->dlrc", "dlrc->imrc")

clpn_consistent_edges <- clpn_all_edges_table %>%
  dplyr::filter(Sig_FDR, Beta > 0) %>%
  dplyr::mutate(Pair_Key = paste0(From, "->", To)) %>%
  dplyr::filter(!(Pair_Key %in% synonymous_pairs)) %>%
  dplyr::left_join(node_meta %>% dplyr::select(From = Feature, From_Name = Clean_Name, From_Dom = Domain), by = "From") %>%
  dplyr::left_join(node_meta %>% dplyr::select(To = Feature,   To_Name = Clean_Name,   To_Dom = Domain),   by = "To") %>%
  dplyr::group_by(State, From, To, From_Name, To_Name, From_Dom, To_Dom) %>%
  dplyr::summarise(
    CrossDom      = (first(From_Dom) != first(To_Dom)),
    N_Cohorts_Sig = n_distinct(Cohort),
    Mean_Beta     = round(mean(Beta), 3),
    Min_Beta      = round(min(Beta), 3),
    Max_Beta      = round(max(Beta), 3),
    Cohorts_List  = paste(sort(unique(gsub(" \\(.*\\)", "", Cohort))), collapse = ", "),
    .groups = "drop"
  ) %>%
  dplyr::filter(N_Cohorts_Sig >= 3) %>%
  dplyr::mutate(Path = paste0(From_Name, " -> ", To_Name)) %>%
  dplyr::arrange(State, desc(N_Cohorts_Sig), desc(Mean_Beta))

# Plot 1: CLPN Out-Expected Influence Bubble Matrix with CS(cor=0.7) annotation
feat_ord <- clpn_centrality_table %>%
  dplyr::group_by(Clean_Name) %>%
  dplyr::summarise(Tot = sum(OutEI_FDR), .groups = "drop") %>%
  dplyr::arrange(Tot) %>% dplyr::pull(Clean_Name)

bub_df <- clpn_centrality_table %>%
  dplyr::left_join(clpn_audit_table %>% dplyr::select(Cohort, State, CS_OutEI_07), by = c("Cohort", "State")) %>%
  dplyr::mutate(
    Cohort     = factor(Cohort, levels = c("SHARE (Europe)", "HRS (USA)", "CHARLS (China)", "ELSA (UK)")),
    State_Lbl  = factor(gsub("State ", "S", State), levels = c("S1", "S2", "S3", "S4")),
    Clean_Name = factor(Clean_Name, levels = feat_ord)
  )

fig_clpn_bub <- ggplot(bub_df, aes(x = State_Lbl, y = Clean_Name)) +
  geom_point(aes(size = OutEI_FDR, fill = OutEI_FDR), shape = 21, color = "grey30", stroke = 0.4) +
  scale_fill_viridis_c(option = "inferno", direction = -1, name = "BH-FDR Out-EI\n(Beta Sum)") +
  scale_size_continuous(range = c(0.5, 6.5), name = "BH-FDR Out-EI\n(Beta Sum)") +
  facet_wrap(~ Cohort, nrow = 1) + theme_minimal(base_size = 10.5) +
  labs(title = "State-Specific Cross-Lagged Panel Network (CLPN) Out-Expected Influence Across Four Cohorts",
       subtitle = "Adjusted for exact age, sex, exact T0->T1 interval & IPW | BH-FDR < 0.05 filtered",
       x = "Baseline Manifold State", y = NULL) +
  theme(strip.text = element_text(face = "bold", size = 10.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        plot.title = element_text(face = "bold", hjust = 0.5, size = 12.5),
        legend.position = "bottom")
ggsave(file.path(out_dir, "Panel_07_1_CLPN_OutEI_Bubble_FDR_CS.pdf"),
       plot = fig_clpn_bub, width = 14.5, height = 8.0, device = cairo_pdf)

# Plot 2: Replicated CLPN pathways (>=3 cohorts) & 16-network CS stability audit
p_cs <- ggplot(clpn_audit_table %>% dplyr::mutate(Cohort = factor(Cohort, levels = c("SHARE (Europe)", "HRS (USA)", "CHARLS (China)", "ELSA (UK)"))),
               aes(x = State, y = CS_OutEI_07, fill = Cohort)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.65, color = "black", linewidth = 0.3) +
  geom_hline(yintercept = 0.25, linetype = "dashed", color = "#C99700", linewidth = 0.6) +
  geom_hline(yintercept = 0.50, linetype = "dashed", color = "#117733", linewidth = 0.6) +
  scale_fill_manual(values = c("SHARE (Europe)" = "#332288", "HRS (USA)" = "#44AA99",
                               "CHARLS (China)" = "#C99700", "ELSA (UK)" = "#CC3311")) +
  coord_cartesian(ylim = c(0, 0.85)) + theme_minimal(base_size = 10.5) +
  labs(title = "A. Network Out-EI Stability Coefficient CS(cor=0.7)",
       subtitle = "Dashed lines: 0.25 minimum & 0.50 preferred stability thresholds",
       x = NULL, y = "CS(cor = 0.7)", fill = NULL) +
  theme(plot.title = element_text(face = "bold"), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        legend.position = "bottom")

p_ed <- ggplot(clpn_consistent_edges %>% dplyr::mutate(Path_Lbl = paste0("[", gsub("State ", "S", State), "] ", Path)),
               aes(x = Mean_Beta, y = reorder(Path_Lbl, Mean_Beta), color = CrossDom)) +
  geom_errorbarh(aes(xmin = Min_Beta, xmax = Max_Beta), height = 0.2, linewidth = 0.65) +
  geom_point(size = 2.6) +
  scale_color_manual(values = c("FALSE" = "#332288", "TRUE" = "#CC3311"),
                     labels = c("FALSE" = "Within-Domain", "TRUE" = "Cross-Domain"), name = "Edge Type") +
  theme_minimal(base_size = 10.5) +
  labs(title = "B. Replicated Substantive Cross-Lagged Pathways (>=3 Cohorts, BH-FDR < 0.05)",
       subtitle = "Points = mean beta; bars = min-max range across replicating cohorts (synonymous pairs excluded)",
       x = "Standardized Cross-Lagged Beta", y = NULL) +
  theme(plot.title = element_text(face = "bold"), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        legend.position = "bottom")

ggsave(file.path(out_dir, "Panel_07_2_CLPN_Consistent_Pathways_and_CS.pdf"),
       plot = (p_cs | p_ed) + plot_layout(widths = c(1.0, 1.35)), width = 15.0, height = 6.8, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 2. Four-Cohort 5-Domain 3-Wave Stationary & Unconstrained RI-CLPM (lavaan)
# ------------------------------------------------------------------------------
cat("  [2/3] Fitting four-cohort 5-domain 3-wave stationary and unconstrained RI-CLPM...\n")

domain_defs <- list(
  WG = list(vars = c("lgrip", "rgrip"),                                            rev = TRUE,  lbl = "Weak Grip"),
  MB = list(vars = c("chaira", "climsa", "lifta", "stoopa", "armsa", "dimea"),     rev = FALSE, lbl = "Mobility Lim."),
  AD = list(vars = c("dressa", "batha", "eata", "beda", "toilta"),                 rev = FALSE, lbl = "Basic ADL"),
  IA = list(vars = c("medsa", "moneya", "shopa", "mealsa"),                        rev = FALSE, lbl = "IADL Diff."),
  CG = list(vars = c("imrc", "dlrc"),                                              rev = TRUE,  lbl = "Poor Recall")
)
dom_codes  <- names(domain_defs)
dom_labels <- setNames(sapply(domain_defs, `[[`, "lbl"), dom_codes)

build_riclpm_syntax <- function(stationary = TRUE) {
  lines <- character(0)
  # 1. Between-person random intercepts (loadings fixed to 1 across T0, T1, T2)
  for (d in dom_codes) {
    lines <- c(lines, sprintf("RI_%s =~ 1*%s_T0 + 1*%s_T1 + 1*%s_T2", d, d, d, d))
  }
  # 2. Within-person occasion-specific latent deviations (error variances fixed to 0)
  for (d in dom_codes) {
    for (tp in c("T0", "T1", "T2")) {
      lines <- c(lines, sprintf("w%s_%s =~ 1*%s_%s", d, tp, d, tp))
      lines <- c(lines, sprintf("%s_%s ~~ 0*%s_%s", d, tp, d, tp))
    }
  }
  # 3. Within-person autoregressive & cross-lagged regressions (T0->T1 and T1->T2)
  for (to_d in dom_codes) {
    rhs1 <- character(0); rhs2 <- character(0)
    for (fr_d in dom_codes) {
      if (stationary) {
        lbl <- sprintf("b_%s_%s", fr_d, to_d)
        rhs1 <- c(rhs1, sprintf("%s*w%s_T0", lbl, fr_d))
        rhs2 <- c(rhs2, sprintf("%s*w%s_T1", lbl, fr_d))
      } else {
        rhs1 <- c(rhs1, sprintf("b1_%s_%s*w%s_T0", fr_d, to_d, fr_d))
        rhs2 <- c(rhs2, sprintf("b2_%s_%s*w%s_T1", fr_d, to_d, fr_d))
      }
    }
    lines <- c(lines, sprintf("w%s_T1 ~ %s", to_d, paste(rhs1, collapse = " + ")))
    lines <- c(lines, sprintf("w%s_T2 ~ %s", to_d, paste(rhs2, collapse = " + ")))
  }
  # 4. Between-person RI covariances & T0 within-person covariances (RIs orthogonal to w_T0)
  for (i in 1:(length(dom_codes) - 1)) {
    for (j in (i + 1):length(dom_codes)) {
      d1 <- dom_codes[i]; d2 <- dom_codes[j]
      lines <- c(lines, sprintf("RI_%s ~~ RI_%s", d1, d2))
      lines <- c(lines, sprintf("w%s_T0 ~~ w%s_T0", d1, d2))
    }
  }
  for (d1 in dom_codes) {
    for (d2 in dom_codes) {
      lines <- c(lines, sprintf("RI_%s ~~ 0*w%s_T0", d1, d2))
    }
  }
  paste(lines, collapse = "\n")
}

syn_stationary    <- build_riclpm_syntax(stationary = TRUE)
syn_unconstrained <- build_riclpm_syntax(stationary = FALSE)

riclpm_fit_table   <- data.frame()
riclpm_within_full <- data.frame()
riclpm_between_ri  <- data.frame()

for (nm in names(cohort_raw_cfg)) {
  cfg <- cohort_raw_cfg[[nm]]
  cat(sprintf("    Fitting 3-wave RI-CLPM [%s]...\n", cfg$label))
  
  dw <- riclpm_wide_list[[nm]] %>%
    dplyr::filter(!is.na(Exact_Baseline_Age)) %>%
    dplyr::mutate(
      Sex_Female = ifelse(ragender %in% c(0, 2), 1L, 0L),
      ipw_norm   = ifelse(is.na(ipw_weight) | ipw_weight <= 0, 1, ipw_weight)
    )
  dw$ipw_norm <- dw$ipw_norm / mean(dw$ipw_norm, na.rm = TRUE)
  
  # Construct T0-anchored standardized domain composites and residualize for baseline age & sex
  df_mod <- data.frame(ipw_norm = dw$ipw_norm)
  for (d in dom_codes) {
    spec <- domain_defs[[d]]
    # Standardize each item using T0 mean/SD to preserve longitudinal comparability
    item_t0_m <- sapply(spec$vars, function(v) mean(dw[[paste0(v, "_T0")]], na.rm = TRUE))
    item_t0_s <- sapply(spec$vars, function(v) sd(dw[[paste0(v, "_T0")]],   na.rm = TRUE))
    item_t0_s[is.na(item_t0_s) | item_t0_s == 0] <- 1
    
    raw_dom <- list()
    for (tp in c("T0", "T1", "T2")) {
      mat_tp <- sapply(seq_along(spec$vars), function(k) {
        z <- (dw[[paste0(spec$vars[k], "_", tp)]] - item_t0_m[k]) / item_t0_s[k]
        if (spec$rev) -1 * z else z
      })
      m_tp <- rowMeans(mat_tp, na.rm = TRUE)
      m_tp[is.nan(m_tp)] <- NA_real_
      raw_dom[[tp]] <- m_tp
    }
    
    # Residualize T0/T1/T2 domain scores on baseline age and sex using T0 regression scale
    fit_age0 <- lm(raw_dom$T0 ~ dw$Exact_Baseline_Age + dw$Sex_Female)
    cf0      <- coef(fit_age0)
    pred0    <- cf0[1] + cf0[2] * dw$Exact_Baseline_Age + cf0[3] * dw$Sex_Female
    r0_sd    <- sd(raw_dom$T0 - pred0, na.rm = TRUE)
    r0_mu    <- mean(raw_dom$T0 - pred0, na.rm = TRUE)
    
    for (tp in c("T0", "T1", "T2")) {
      df_mod[[paste0(d, "_", tp)]] <- ((raw_dom[[tp]] - pred0) - r0_mu) / r0_sd
    }
  }
  
  obs_15  <- setdiff(colnames(df_mod), "ipw_norm")
  comp_15 <- round(mean(complete.cases(df_mod[, obs_15, drop = FALSE])) * 100, 1)
  
  fit_stat <- lavaan(syn_stationary, data = df_mod, estimator = "MLR", missing = "fiml",
                     sampling.weights = "ipw_norm", auto.var = TRUE, auto.cov.y = FALSE, meanstructure = TRUE)
  fit_unc  <- lavaan(syn_unconstrained, data = df_mod, estimator = "MLR", missing = "fiml",
                     sampling.weights = "ipw_norm", auto.var = TRUE, auto.cov.y = FALSE, meanstructure = TRUE)
  
  extract_fit <- function(f_obj, m_type) {
    fm <- fitMeasures(f_obj, c("chisq.scaled", "df", "cfi.robust", "tli.robust",
                               "rmsea.robust", "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "srmr", "bic"))
    data.frame(
      Cohort = cfg$label, Model_Type = m_type, Estimator_Mode = "MLR_FIML_IPW",
      N_Used = nrow(df_mod), Complete_15_Pct = comp_15,
      Med_T0_T1_Yr = round(median(dw$dt_T0_T1, na.rm = TRUE), 2),
      Med_T1_T2_Yr = round(median(dw$dt_T1_T2, na.rm = TRUE), 2),
      ChiSq_Scaled = round(unname(fm["chisq.scaled"]), 1),
      DF           = unname(fm["df"]),
      CFI_Robust   = round(unname(fm["cfi.robust"]), 4),
      TLI_Robust   = round(unname(fm["tli.robust"]), 4),
      RMSEA_Robust = round(unname(fm["rmsea.robust"]), 4),
      RMSEA_90CI   = sprintf("%.4f-%.4f", fm["rmsea.ci.lower.robust"], fm["rmsea.ci.upper.robust"]),
      SRMR         = round(unname(fm["srmr"]), 4),
      BIC          = round(unname(fm["bic"]), 1),
      stringsAsFactors = FALSE
    )
  }
  riclpm_fit_table <- dplyr::bind_rows(
    riclpm_fit_table,
    extract_fit(fit_stat, "Stationary_RI_CLPM"),
    extract_fit(fit_unc,  "Unconstrained_RI_CLPM")
  )
  
  # Extract within-person standardized paths (from T0->T1 of stationary model) & BH-FDR across 20 CL paths
  std_sol <- standardizedSolution(fit_stat, type = "std.all")
  wp_sub  <- std_sol %>%
    dplyr::filter(op == "~", grepl("_T1$", lhs), grepl("_T0$", rhs)) %>%
    dplyr::mutate(
      From_Code = gsub("^w|_T0$", "", rhs),
      To_Code   = gsub("^w|_T1$", "", lhs),
      From_Dom  = dom_labels[From_Code],
      To_Dom    = dom_labels[To_Code],
      Path_Type = ifelse(From_Code == To_Code, "Autoregressive", "Cross-Lagged"),
      Path      = paste0(From_Dom, " -> ", To_Dom)
    )
  
  cl_idx <- which(wp_sub$Path_Type == "Cross-Lagged")
  wp_sub$Q_FDR <- NA_real_
  wp_sub$Q_FDR[cl_idx] <- p.adjust(wp_sub$pvalue[cl_idx], method = "BH")
  
  riclpm_within_full <- dplyr::bind_rows(
    riclpm_within_full,
    wp_sub %>% dplyr::transmute(
      Cohort = cfg$label, Path_Type, From_Dom, To_Dom, Path,
      Std_Beta = est.std, SE = se, CI_Low = ci.lower, CI_High = ci.upper, P_val = pvalue, Q_FDR
    )
  )
  
  # Extract between-person random-intercept correlations (10 domain pairs)
  ri_sub <- std_sol %>%
    dplyr::filter(op == "~~", grepl("^RI_", lhs), grepl("^RI_", rhs), lhs != rhs) %>%
    dplyr::transmute(
      Cohort = cfg$label,
      Dom1   = dom_labels[gsub("^RI_", "", lhs)],
      Dom2   = dom_labels[gsub("^RI_", "", rhs)],
      Pair   = paste0(Dom1, " <-> ", Dom2),
      RI_r   = est.std, CI_Low = ci.lower, CI_High = ci.upper, P_val = pvalue
    )
  riclpm_between_ri <- dplyr::bind_rows(riclpm_between_ri, ri_sub)
}

# Cross-cohort replication ranking for the 20 within-person cross-lagged paths
riclpm_replicated <- riclpm_within_full %>%
  dplyr::filter(Path_Type == "Cross-Lagged") %>%
  dplyr::group_by(Path, From_Dom, To_Dom) %>%
  dplyr::summarise(
    Pos_FDR        = sum(!is.na(Q_FDR) & Q_FDR < 0.05 & Std_Beta > 0),
    Neg_FDR        = sum(!is.na(Q_FDR) & Q_FDR < 0.05 & Std_Beta < 0),
    Mean_SHARE_HRS = round(mean(Std_Beta[Cohort %in% c("SHARE (Europe)", "HRS (USA)")], na.rm = TRUE), 4),
    Mean_All4      = round(mean(Std_Beta, na.rm = TRUE), 4),
    Min_Beta       = round(min(Std_Beta, na.rm = TRUE), 3),
    Max_Beta       = round(max(Std_Beta, na.rm = TRUE), 3),
    Sig_Cohorts    = paste(sort(gsub(" \\(.*\\)", "", Cohort[!is.na(Q_FDR) & Q_FDR < 0.05 & Std_Beta > 0])), collapse = ", "),
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(Pos_FDR), desc(Mean_SHARE_HRS))

# Plot 3: Four-Cohort RI-CLPM (Between-Person RI Correlations & Within-Person Cross-Lagged Beta, no cell asterisks)
dom_ord <- c("Weak Grip", "Mobility Lim.", "Basic ADL", "IADL Diff.", "Poor Recall")

ri_sym <- dplyr::bind_rows(
  riclpm_between_ri %>% dplyr::select(Cohort, D1 = Dom1, D2 = Dom2, RI_r),
  riclpm_between_ri %>% dplyr::select(Cohort, D1 = Dom2, D2 = Dom1, RI_r)
) %>%
  dplyr::mutate(Cohort = factor(Cohort, levels = c("SHARE (Europe)", "HRS (USA)", "CHARLS (China)", "ELSA (UK)")),
                D1 = factor(D1, levels = dom_ord), D2 = factor(D2, levels = rev(dom_ord)))

p_ri_between <- ggplot(ri_sym, aes(x = D1, y = D2, fill = RI_r)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", RI_r)), size = 2.9, fontface = "bold") +
  scale_fill_gradient2(low = "#332288", mid = "white", high = "#CC3311", midpoint = 0,
                       limits = c(-0.2, 0.9), oob = scales::squish, name = "Between-Person\nRI Corr (r)") +
  facet_wrap(~ Cohort, nrow = 1) + theme_minimal(base_size = 10.5) +
  labs(title = "A. Stable Between-Person Random-Intercept Correlations (Age/Sex Adjusted)", x = NULL, y = NULL) +
  theme(plot.title = element_text(face = "bold", size = 11, margin = margin(b = 6)),
        strip.text = element_text(face = "bold"), axis.text.x = element_text(angle = 30, hjust = 1),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6), panel.grid = element_blank())

wp_hm <- riclpm_within_full %>%
  dplyr::filter(Path_Type == "Cross-Lagged") %>%
  dplyr::mutate(Cohort   = factor(Cohort, levels = c("SHARE (Europe)", "HRS (USA)", "CHARLS (China)", "ELSA (UK)")),
                From_Dom = factor(From_Dom, levels = rev(dom_ord)),
                To_Dom   = factor(To_Dom,   levels = dom_ord))

p_ri_within <- ggplot(wp_hm, aes(x = To_Dom, y = From_Dom, fill = Std_Beta)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%+.2f", Std_Beta)), size = 2.9, fontface = "bold") +
  scale_fill_gradient2(low = "#332288", mid = "white", high = "#CC3311", midpoint = 0,
                       limits = c(-0.15, 0.15), oob = scales::squish, name = "Within-Person\nStd. Beta") +
  facet_wrap(~ Cohort, nrow = 1) + theme_minimal(base_size = 10.5) +
  labs(title = "B. Within-Person Cross-Lagged Cascades (Rows: Wave t -> Columns: Wave t+1)",
       x = "Target Domain (Wave t+1)", y = "Origin Domain (Wave t)") +
  theme(plot.title = element_text(face = "bold", size = 11, margin = margin(t = 8, b = 6)),
        strip.text = element_text(face = "bold"), axis.text.x = element_text(angle = 30, hjust = 1),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6), panel.grid = element_blank())

ggsave(file.path(out_dir, "Panel_07_3_RICLPM_WithinPerson_CrossLagged.pdf"),
       plot = (p_ri_between / p_ri_within) + plot_layout(heights = c(1, 1.05)),
       width = 14.5, height = 9.4, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 3. Save Assets & Export All 9 CSV Tables
# ------------------------------------------------------------------------------
cat("  [3/3] Saving Phase 4B CLPN & RI-CLPM assets and CSV tables...\n")

save(
  clpn_audit_table, clpn_all_edges_table, clpn_centrality_table,
  clpn_consistent_hubs, clpn_consistent_edges,
  riclpm_fit_table, riclpm_within_full, riclpm_between_ri, riclpm_replicated,
  file = file.path(out_dir, "Phase4B_CLPN_RICLPM_Assets.RData")
)

write.csv(clpn_audit_table,      file.path(out_dir, "Table_07_1_CLPN_Network_Audit_and_CS.csv"),         row.names = FALSE)
write.csv(clpn_all_edges_table,  file.path(out_dir, "Table_07_2_CLPN_AllEdges_FDR_Boot95CI.csv"),        row.names = FALSE)
write.csv(clpn_centrality_table, file.path(out_dir, "Table_07_3_CLPN_Node_Centrality_Boot95CI.csv"),     row.names = FALSE)
write.csv(clpn_consistent_hubs,  file.path(out_dir, "Table_07_4_CLPN_Consistent_Hubs_GE3Cohorts.csv"),   row.names = FALSE)
write.csv(clpn_consistent_edges, file.path(out_dir, "Table_07_5_CLPN_Consistent_Edges_GE3Cohorts.csv"),  row.names = FALSE)
write.csv(riclpm_fit_table,      file.path(out_dir, "Table_07_6_RICLPM_Model_Fit_Summary.csv"),          row.names = FALSE)
write.csv(riclpm_within_full,    file.path(out_dir, "Table_07_7_RICLPM_WithinPerson_Paths_Full.csv"),    row.names = FALSE)
write.csv(riclpm_between_ri,     file.path(out_dir, "Table_07_8_RICLPM_BetweenPerson_RI_Corrs.csv"),     row.names = FALSE)
write.csv(riclpm_replicated,     file.path(out_dir, "Table_07_9_RICLPM_CrossCohort_Replicated_Paths.csv"), row.names = FALSE)

cat("[Script 07] Completed successfully. All assets saved to results/07_clpn_riclpm_networks/.\n")