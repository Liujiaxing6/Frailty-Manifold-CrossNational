# ==============================================================================
# Script 05: Independent Blood Biomarker Validation, Levine PhenoAgeAccel,
#            Four-Level Nested Adjustment & Component Substitution Audit
#
# Inputs (from Scripts 01-02 and ./data/):
#   - ./results/01_harmonization/Stage0_Ready_For_DDRTree.RData
#   - ./results/01_harmonization/Stage0_Baseline_and_Longitudinal_Matrix.RData
#   - ./results/01_harmonization/Stage0_Revision_Assets.RData
#   - ./results/02_manifold_topology/Stage1_DDRTree_and_Projections.RData
#   - ./results/02_manifold_topology/Phase2_Independent_Topology_Assets.RData
#   - ./data/hrs.RData, ./data/charls.RData
#
# Outputs (written to ./results/05_biomarker_validation/):
#   - Phase3B_Biomarker_Validation_Assets.RData
#   - 8 audit/regression CSV tables & 3 publication-grade PDF figures
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ranger)
  library(mice)
  library(haven)
  library(sandwich)
  library(lmtest)
  library(patchwork)
  library(scales)
})

data_dir <- "data"
dir_01   <- file.path("results", "01_harmonization")
dir_02   <- file.path("results", "02_manifold_topology")
out_dir  <- file.path("results", "05_biomarker_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

core_features <- c(
  "lgrip", "rgrip", "dressa", "batha", "eata", "beda", "toilta",
  "medsa", "moneya", "shopa", "mealsa", "chaira", "climsa",
  "lifta", "stoopa", "armsa", "dimea", "imrc", "dlrc"
)
reverse_vars <- c("lgrip", "rgrip", "imrc", "dlrc")
zap_num      <- function(x) suppressWarnings(as.numeric(haven::zap_labels(x)))

pub_state_colors <- c("State 1" = "#332288", "State 2" = "#44AA99",
                      "State 3" = "#C99700", "State 4" = "#CC3311")

cat("[Script 05] Loading upstream assets from Scripts 01-02 and raw HRS/CHARLS...\n")
load(file.path(dir_01, "Stage0_Ready_For_DDRTree.RData"))
load(file.path(dir_01, "Stage0_Baseline_and_Longitudinal_Matrix.RData"))
load(file.path(dir_01, "Stage0_Revision_Assets.RData"))
load(file.path(dir_02, "Stage1_DDRTree_and_Projections.RData"))
load(file.path(dir_02, "Phase2_Independent_Topology_Assets.RData"))
load(file.path(data_dir, "hrs.RData"))
load(file.path(data_dir, "charls.RData"))

# Helper functions
safe_age_vec <- function(df, yr_col) {
  get_num <- function(col_nm) if (col_nm %in% colnames(df)) zap_num(df[[col_nm]]) else rep(NA_real_, nrow(df))
  dplyr::coalesce(get_num("age"), get_num("ragey_e"), get_num(yr_col) - get_num("rabyear"))
}

safe_z_rowmeans <- function(mat) {
  m <- rowMeans(mat, na.rm = TRUE)
  m[is.nan(m)] <- NA_real_
  as.numeric(scale(m))
}

# Lock global 0-100 anchored pseudotime bounds from aligned SHARE derivation cohort
pt_sh_vec     <- as.numeric(heatmap_data$Pseudotime)
pt_min_global <- min(pt_sh_vec, na.rm = TRUE)
pt_max_global <- max(pt_sh_vec, na.rm = TRUE)

# ------------------------------------------------------------------------------
# 1. Frozen Baseline Preprocessing Engines (HRS & CHARLS) & Same-Wave Rockwood FI
# ------------------------------------------------------------------------------
cat("  [1/6] Fitting frozen baseline preprocessing parameters for HRS and CHARLS...\n")

fit_cohort_preproc <- function(base_df, ready_df, label) {
  mat_core <- base_df %>% dplyr::select(all_of(core_features)) %>% mutate(across(everything(), zap_num))
  imp1     <- complete(mice(mat_core, m = 1, maxit = 1, method = "pmm", printFlag = FALSE, seed = 2026), 1)
  
  med_ry <- median(zap_num(base_df$rabyear),  na.rm = TRUE)
  med_rg <- median(zap_num(base_df$ragender), na.rm = TRUE)
  cov_ry <- ifelse(is.na(zap_num(base_df$rabyear)),  med_ry, zap_num(base_df$rabyear))
  cov_rg <- factor(ifelse(is.na(zap_num(base_df$ragender)), med_rg, zap_num(base_df$ragender)))
  
  prm  <- list(med_ry = med_ry, med_rg = med_rg, gender_levels = levels(cov_rg), feat = list())
  cors <- numeric(length(core_features)); names(cors) <- core_features
  for (f in core_features) {
    v_raw <- imp1[[f]]
    m_raw <- mean(v_raw, na.rm = TRUE); s_raw <- sd(v_raw, na.rm = TRUE)
    v_sc  <- (v_raw - m_raw) / s_raw
    flm   <- lm(v_sc ~ cov_ry + cov_rg)
    m_res <- mean(flm$residuals, na.rm = TRUE); s_res <- sd(flm$residuals, na.rm = TRUE)
    v_fin <- (flm$residuals - m_res) / s_res
    prm$feat[[f]] <- list(raw_mean = m_raw, raw_sd = s_raw, lm_coef = coef(flm),
                          resid_mean = m_res, resid_sd = s_res)
    cors[f] <- cor(v_fin, as.numeric(ready_df[[f]]), use = "complete.obs")
  }
  cat(sprintf("    [%s] Frozen baseline preproc verification: min Pearson r = %.6f\n", label, min(cors)))
  prm$min_repro_r <- min(cors)
  prm
}

hrs_preproc    <- fit_cohort_preproc(hrs_base,    hrs_ready,    "HRS")
charls_preproc <- fit_cohort_preproc(charls_base, charls_ready, "CHARLS")

project_wave_phenotype <- function(df_wave, preproc_obj) {
  mat_core <- df_wave %>% dplyr::select(all_of(core_features)) %>% mutate(across(everything(), zap_num))
  imp_mat  <- if (anyNA(mat_core)) {
    complete(mice(mat_core, m = 1, maxit = 1, method = "pmm", printFlag = FALSE, seed = 2026), 1)
  } else mat_core
  
  ry     <- zap_num(df_wave$rabyear);  ry[is.na(ry)] <- preproc_obj$med_ry
  rg     <- zap_num(df_wave$ragender); rg[is.na(rg)] <- preproc_obj$med_rg
  rg_fac <- factor(rg, levels = preproc_obj$gender_levels)
  
  std_mat <- imp_mat
  for (f in core_features) {
    pf     <- preproc_obj$feat[[f]]
    v_sc   <- (imp_mat[[f]] - pf$raw_mean) / pf$raw_sd
    coefs  <- pf$lm_coef
    pred_c <- rep(unname(coefs["(Intercept)"]), length(v_sc))
    if ("cov_ry" %in% names(coefs)) pred_c <- pred_c + unname(coefs["cov_ry"]) * ry
    for (gt in grep("^cov_rg", names(coefs), value = TRUE)) {
      pred_c <- pred_c + unname(coefs[gt]) * as.numeric(as.character(rg_fac) == sub("^cov_rg", "", gt))
    }
    std_mat[[f]] <- ((v_sc - pred_c) - pf$resid_mean) / pf$resid_sd
  }
  
  al19 <- std_mat
  for (rv in reverse_vars) al19[[rv]] <- -1 * al19[[rv]]
  pt_raw <- as.numeric(predictions(predict(rf_pt_sh, data = std_mat)))
  
  data.frame(
    State           = relevel(factor(predictions(predict(rf_state_sh, data = std_mat)), levels = c("1", "2", "3", "4")), ref = "1"),
    Pseudotime      = pt_raw,
    Pseudotime_Norm = pmin(pmax((pt_raw - pt_min_global) / (pt_max_global - pt_min_global) * 100, 0), 100),
    dim1            = as.numeric(predictions(predict(rf_d1_sh, data = std_mat))),
    dim2            = as.numeric(predictions(predict(rf_d2_sh, data = std_mat))),
    FI_19           = rowMeans(al19, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

compute_wave_rockwood_bundle <- function(df_rows, cohort_key) {
  vmap <- if (cohort_key == "HRS") {
    list(srh = "shlt", dep = "cesd",   dsight = "dsight", nsight = "nsight",
         hear = "hearing", fall = "fall",      urine = "urinai", bmi = "bmi",
         vgact = "vgactx", mdact = "mdactx")
  } else {
    list(srh = "srh",  dep = "cesd10", dsight = "eyesight_distance", nsight = "eyesight_close",
         hear = "hear",    fall = "fall_down", urine = "urina",  bmi = "bmi",
         vgact = "vgact_c", mdact = "mdact_c")
  }
  
  adl_ref <- rowSums(sapply(c("dressa", "batha", "eata", "beda", "toilta"),
                            function(v) ifelse(zap_num(df_rows[[v]]) > 0, 1, 0)), na.rm = TRUE)
  sex_vec <- zap_num(df_rows$ragender)
  fi_mat  <- list()
  
  for (v in c("dressa", "batha", "eata", "beda", "toilta",
              "medsa", "moneya", "shopa", "mealsa", "phonea",
              "chaira", "climsa", "lifta", "stoopa", "armsa", "dimea")) {
    if (v %in% colnames(df_rows)) {
      rv <- zap_num(df_rows[[v]])
      fi_mat[[v]] <- ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0))
    }
  }
  
  lg <- zap_num(df_rows$lgrip); rg <- zap_num(df_rows$rgrip)
  max_grip <- ifelse(is.na(lg) & is.na(rg), NA_real_, pmax(lg, rg, na.rm = TRUE))
  grip_def <- rep(NA_real_, length(max_grip))
  for (g in unique(na.omit(sex_vec))) {
    idx <- which(sex_vec == g & !is.na(max_grip))
    if (length(idx) > 20) grip_def[idx] <- ifelse(max_grip[idx] <= quantile(max_grip[idx], 0.20, na.rm = TRUE), 1, 0)
  }
  fi_mat[["max_grip_low"]] <- grip_def
  
  im <- zap_num(df_rows$imrc); dl <- zap_num(df_rows$dlrc)
  tot_rec <- ifelse(is.na(im) & is.na(dl), NA_real_, ifelse(is.na(im), dl * 2, ifelse(is.na(dl), im * 2, im + dl)))
  fi_mat[["cog_recall_low"]] <- ifelse(is.na(tot_rec), NA_real_, ifelse(tot_rec <= quantile(tot_rec, 0.20, na.rm = TRUE), 1, 0))
  
  if ("slfmem" %in% colnames(df_rows)) {
    rv <- zap_num(df_rows$slfmem)
    rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
    fi_mat[["slfmem"]] <- if (!is.na(rd) && rd >= 0) pmin(pmax((rv - 1) / 4, 0), 1) else pmin(pmax((5 - rv) / 4, 0), 1)
  }
  
  dis_cols <- character(0)
  for (d in c("hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", "arthre", "psyche")) {
    if (d %in% colnames(df_rows)) {
      rv <- zap_num(df_rows[[d]]); cn <- paste0("dis_", d)
      fi_mat[[cn]] <- ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0))
      dis_cols <- c(dis_cols, cn)
    }
  }
  cog_c <- intersect(c("alzhe", "demene", "memrye", "alzdeme"), colnames(df_rows))
  if (length(cog_c) > 0) {
    cmat <- sapply(cog_c, function(v) zap_num(df_rows[[v]]))
    if (is.null(dim(cmat))) cmat <- matrix(cmat, ncol = 1)
    fi_mat[["dis_cog"]] <- ifelse(rowSums(!is.na(cmat)) == 0, NA_real_, ifelse(rowSums(cmat > 0, na.rm = TRUE) > 0, 1, 0))
    dis_cols <- c(dis_cols, "dis_cog")
  }
  
  rv <- zap_num(df_rows[[vmap$srh]]); rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
  rng <- range(rv, na.rm = TRUE)
  fi_mat[["srh"]] <- if (!is.na(rd) && rd >= 0) (rv - rng[1]) / max(1, diff(rng)) else (rng[2] - rv) / max(1, diff(rng))
  
  rv <- zap_num(df_rows[[vmap$dep]])
  fi_mat[["dep"]] <- ifelse(is.na(rv), NA_real_, ifelse(rv >= ifelse(vmap$dep == "cesd10", 10, 4), 1, 0))
  
  for (sn in c("dsight", "nsight", "hear")) {
    rv <- zap_num(df_rows[[vmap[[sn]]]]); rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
    fi_mat[[sn]] <- if (!is.na(rd) && rd >= 0) ifelse(rv >= 4, 1, 0) else ifelse(rv <= 2, 1, 0)
  }
  for (gn in c("fall", "urine")) {
    rv <- zap_num(df_rows[[vmap[[gn]]]])
    fi_mat[[gn]] <- ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0))
  }
  bmi_v <- zap_num(df_rows[[vmap$bmi]]); bmi_v <- ifelse(bmi_v < 10 | bmi_v > 80, NA_real_, bmi_v)
  fi_mat[["bmi_risk"]] <- case_when(is.na(bmi_v) ~ NA_real_, bmi_v < 18.5 | bmi_v >= 30 ~ 1, bmi_v >= 25 ~ 0.5, TRUE ~ 0)
  
  for (an in c("vgact", "mdact")) {
    rv <- zap_num(df_rows[[vmap[[an]]]]); rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
    umax <- suppressWarnings(max(rv, na.rm = TRUE))
    fi_mat[[an]] <- if (umax <= 1) ifelse(is.na(rv), NA_real_, ifelse(rv == 0, 1, 0)) else
      if (!is.na(rd) && rd >= 0) ifelse(is.na(rv), NA_real_, ifelse(rv >= umax, 1, 0)) else
        ifelse(is.na(rv), NA_real_, ifelse(rv <= min(rv, na.rm = TRUE), 1, 0))
  }
  
  M       <- do.call(cbind, fi_mat)
  n_av    <- rowSums(!is.na(M))
  M_nodis <- M[, setdiff(colnames(M), dis_cols), drop = FALSE]
  n_av_nd <- rowSums(!is.na(M_nodis))
  M_dis   <- M[, dis_cols, drop = FALSE]
  get_c   <- function(cn) if (cn %in% colnames(M)) as.numeric(M[, cn]) else rep(NA_real_, nrow(M))
  
  data.frame(
    Rockwood_FI           = ifelse(n_av    >= ceiling(0.80 * ncol(M)),       rowSums(M,       na.rm = TRUE) / n_av,    NA_real_),
    Rockwood_FI_NoDisease = ifelse(n_av_nd >= ceiling(0.80 * ncol(M_nodis)), rowSums(M_nodis, na.rm = TRUE) / n_av_nd, NA_real_),
    Wave_DisCount         = ifelse(rowSums(!is.na(M_dis)) == 0, NA_real_, rowSums(M_dis, na.rm = TRUE)),
    Wave_Diabe            = get_c("dis_diabe"),
    Wave_Hearte           = get_c("dis_hearte"),
    Wave_Hibpe            = get_c("dis_hibpe"),
    Wave_ADL5             = adl_ref,
    stringsAsFactors      = FALSE
  )
}

# ------------------------------------------------------------------------------
# 2. Biomarker Cleaning, Levine (2018) PhenoAge & 4-Level HC1 Regression Suite
# ------------------------------------------------------------------------------
clean_biomarker_vec <- function(x, lo_phys = -Inf, hi_phys = Inf, log_tf = FALSE, winsor_p = c(0.01, 0.99)) {
  x     <- as.numeric(x)
  n_raw <- sum(!is.na(x))
  bad   <- !is.na(x) & (x < lo_phys | x > hi_phys)
  x[bad] <- NA_real_
  
  n_win <- 0L
  if (sum(!is.na(x)) >= 20) {
    qs    <- quantile(x, probs = winsor_p, na.rm = TRUE, names = FALSE)
    n_win <- sum(!is.na(x) & (x < qs[1] | x > qs[2]))
    x     <- pmin(pmax(x, qs[1]), qs[2])
  }
  
  x_tf <- if (log_tf) {
    mp <- suppressWarnings(min(x, na.rm = TRUE))
    if (!is.na(mp) && is.finite(mp) && mp <= 0) log1p(pmax(x, 0)) else log(x)
  } else x
  
  list(raw_clean = x, transformed = x_tf, z = as.numeric(scale(x_tf)),
       n_raw = n_raw, n_phys_drop = sum(bad), n_winsor = n_win)
}

# Levine et al. (2018) PhenoAge with strict SI unit conversions for HRS VBS
calc_levine_phenoage <- function(df) {
  alb_gl     <- df$PALB_cl   * 10       # g/dL -> g/L
  creat_umol <- df$PCR_cl    * 88.4     # mg/dL -> umol/L
  glu_mmol   <- df$PGLUFF_cl / 18.0182  # mg/dL -> mmol/L
  ln_crp     <- log(df$PCRP_cl / 10)    # mg/L -> mg/dL -> ln(mg/dL)
  
  xb <- -19.9067 - 0.0336 * alb_gl + 0.0095 * creat_umol + 0.1953 * glu_mmol +
    0.0954 * ln_crp - 0.0120 * df$PLYMP_cl + 0.0268 * df$PMCV_cl +
    0.3306 * df$PRDW_cl + 0.00188 * df$PALKP2_cl + 0.0554 * df$PWBC_cl +
    0.0804 * df$Age_Blood
  
  M <- 1 - exp((-1.51714 * exp(xb)) / 0.0076927)
  M <- ifelse(is.na(M), NA_real_, pmin(pmax(M, 1e-12), 1 - 1e-12))
  pa <- 141.50225 + log(-0.00553 * log(1 - M)) / 0.090165
  pa[!is.finite(pa)] <- NA_real_
  pa
}

run_bio_regression_suite <- function(df, outcome_col, outcome_label, domain_label,
                                     weight_col, extra_covs = character(0), panel_tag,
                                     adj_models = c("M1_Base", "M2_Plus_FI19", "M3b_Plus_RockNoDis", "M3_Plus_Rock38")) {
  out_main <- data.frame(); out_het <- data.frame()
  base_covs <- c("Age_Blood", "Sex_Female", extra_covs)
  
  fit_hc1 <- function(formula_obj, d_in) {
    d_in$w_norm <- d_in[[weight_col]] / mean(d_in[[weight_col]], na.rm = TRUE)
    m <- lm(formula_obj, data = d_in, weights = w_norm)
    lmtest::coeftest(m, vcov. = sandwich::vcovHC(m, type = "HC1"))
  }
  extract_term <- function(ct, tm) {
    if (!(tm %in% rownames(ct))) return(c(est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
    est <- unname(ct[tm, 1]); se <- unname(ct[tm, 2])
    c(est = est, lo = est - 1.96 * se, hi = est + 1.96 * se, p = unname(ct[tm, 4]))
  }
  
  for (mod in adj_models) {
    add_fi <- if (mod == "M2_Plus_FI19") "FI_19" else
      if (mod == "M3b_Plus_RockNoDis") "Rockwood_FI_NoDisease" else
        if (mod == "M3_Plus_Rock38") "Rockwood_FI" else character(0)
    cand_covs <- intersect(c(base_covs, add_fi), colnames(df))
    d_m <- df %>%
      filter(!is.na(.data[[outcome_col]]), !is.na(.data[[weight_col]]), .data[[weight_col]] > 0,
             !is.na(State), !is.na(Age_Blood), !is.na(Sex_Female))
    if (length(cand_covs) > 0) d_m <- d_m[complete.cases(d_m[, cand_covs, drop = FALSE]), , drop = FALSE]
    if (nrow(d_m) < 100) next
    
    covs_use <- cand_covs[sapply(cand_covs, function(v) length(unique(na.omit(d_m[[v]]))) > 1)]
    rhs_cov  <- paste(covs_use, collapse = " + ")
    
    d_m$State <- relevel(factor(d_m$State, levels = c("1", "2", "3", "4")), ref = "1")
    ct_s1 <- tryCatch(fit_hc1(as.formula(paste(outcome_col, "~ State +", rhs_cov)), d_m), error = function(e) NULL)
    ct_pt <- tryCatch(fit_hc1(as.formula(paste(outcome_col, "~ PT_SD +", rhs_cov)), d_m), error = function(e) NULL)
    
    d_m3 <- d_m; d_m3$State <- relevel(d_m3$State, ref = "3")
    ct_s3 <- tryCatch(fit_hc1(as.formula(paste(outcome_col, "~ State +", rhs_cov)), d_m3), error = function(e) NULL)
    
    if (!is.null(ct_s1) && !is.null(ct_pt)) {
      s2 <- extract_term(ct_s1, "State2"); s3 <- extract_term(ct_s1, "State3")
      s4 <- extract_term(ct_s1, "State4"); pt <- extract_term(ct_pt, "PT_SD")
      out_main <- bind_rows(out_main, data.frame(
        Panel = panel_tag, Model = mod, Domain = domain_label, Biomarker = outcome_label,
        N = nrow(d_m), N_S1 = sum(d_m$State == "1"), N_S2 = sum(d_m$State == "2"),
        N_S3 = sum(d_m$State == "3"), N_S4 = sum(d_m$State == "4"),
        Beta_S2 = s2["est"], LO_S2 = s2["lo"], HI_S2 = s2["hi"], P_S2 = s2["p"],
        Beta_S3 = s3["est"], LO_S3 = s3["lo"], HI_S3 = s3["hi"], P_S3 = s3["p"],
        Beta_S4 = s4["est"], LO_S4 = s4["lo"], HI_S4 = s4["hi"], P_S4 = s4["p"],
        Beta_PT = pt["est"], LO_PT = pt["lo"], HI_PT = pt["hi"], P_PT = pt["p"],
        stringsAsFactors = FALSE
      ))
    }
    if (!is.null(ct_s3)) {
      c43 <- extract_term(ct_s3, "State4"); c23 <- extract_term(ct_s3, "State2")
      out_het <- bind_rows(out_het, data.frame(
        Panel = panel_tag, Model = mod, Domain = domain_label, Biomarker = outcome_label,
        N = nrow(d_m), N_S2 = sum(d_m$State == "2"), N_S3 = sum(d_m$State == "3"), N_S4 = sum(d_m$State == "4"),
        Diff_S4_vs_S3 = c43["est"], LO_43 = c43["lo"], HI_43 = c43["hi"], P_43 = c43["p"],
        Diff_S2_vs_S3 = c23["est"], LO_23 = c23["lo"], HI_23 = c23["hi"], P_23 = c23["p"],
        stringsAsFactors = FALSE
      ))
    }
  }
  list(main = out_main, het = out_het)
}

# ------------------------------------------------------------------------------
# 3. HRS 2016 Venous Blood Study (Track 1 Same-Wave & Track 2 Full Sample)
# ------------------------------------------------------------------------------
cat("  [2/6] Running HRS 2016 VBS dual-track PhenoAgeAccel and multi-pathway regressions...\n")

hrs_nearest_pheno <- hrs %>%
  mutate(Subject_ID = as.character(hhidpn), wave_num = zap_num(wave), iwendy_num = zap_num(iwendy)) %>%
  filter(Subject_ID %in% as.character(hrs_vbs_table$Subject_ID), wave_num <= 13) %>%
  filter(rowSums(!is.na(dplyr::select(., lgrip, rgrip))) >= 1) %>%
  arrange(Subject_ID, desc(wave_num)) %>%
  group_by(Subject_ID) %>% slice(1) %>% ungroup()

hrs_pheno_matched <- hrs_nearest_pheno %>%
  transmute(Subject_ID = Subject_ID, Pheno_Wave = wave_num, Pheno_Year = iwendy_num) %>%
  bind_cols(project_wave_phenotype(hrs_nearest_pheno, hrs_preproc),
            compute_wave_rockwood_bundle(hrs_nearest_pheno, "HRS"))

vbs_df <- hrs_vbs_table %>%
  distinct(Subject_ID, .keep_all = TRUE) %>%
  inner_join(hrs_pheno_matched, by = "Subject_ID") %>%
  left_join(hrs_ready %>% transmute(Subject_ID = as.character(hhidpn), ipw_base = as.numeric(ipw_weight)), by = "Subject_ID")

vbs_df$Age_Blood <- safe_age_vec(vbs_df, "iwendy")
vbs_df <- vbs_df %>%
  mutate(
    Sex_Female     = ifelse(ragender %in% c(0, 2), 1L, 0L),
    Lag_Years      = pmax(0, iwendy - Pheno_Year),
    Same_Wave      = (Pheno_Wave == 13),
    Fast_Status    = factor(case_when(PFASTYN == 1 ~ "Fasting", !is.na(PFASTYN) ~ "NonFasting", TRUE ~ "Unknown")),
    VBS_Weight_Pos = ifelse(!is.na(PVBSWGTR) & PVBSWGTR > 0, PVBSWGTR, NA_real_),
    All_Weight     = ifelse(!is.na(PVBSWGTR) & PVBSWGTR > 0, PVBSWGTR,
                            median(PVBSWGTR[!is.na(PVBSWGTR) & PVBSWGTR > 0], na.rm = TRUE)),
    PT_SD          = as.numeric(scale(Pseudotime_Norm))
  )

vbs_clean_specs <- list(
  list(var = "PALB",       lo = 1.5,   hi = 6.5,     log = FALSE, dom = "PhenoAge_Input",   lbl = "Albumin (g/dL)"),
  list(var = "PCR",        lo = 0.2,   hi = 10.0,    log = TRUE,  dom = "PhenoAge_Input",   lbl = "Creatinine (mg/dL)"),
  list(var = "PGLUFF",     lo = 40,    hi = 500,     log = TRUE,  dom = "PhenoAge_Input",   lbl = "Glucose (mg/dL)"),
  list(var = "PCRP",       lo = 0.01,  hi = 100,     log = TRUE,  dom = "Inflammation",     lbl = "CRP (log mg/L)"),
  list(var = "PLYMP",      lo = 2,     hi = 90,      log = FALSE, dom = "PhenoAge_Input",   lbl = "Lymphocyte (%)"),
  list(var = "PMCV",       lo = 55,    hi = 130,     log = FALSE, dom = "PhenoAge_Input",   lbl = "MCV (fL)"),
  list(var = "PRDW",       lo = 10,    hi = 30,      log = FALSE, dom = "PhenoAge_Input",   lbl = "RDW (%)"),
  list(var = "PALKP2",     lo = 15,    hi = 600,     log = TRUE,  dom = "PhenoAge_Input",   lbl = "ALP (U/L)"),
  list(var = "PWBC",       lo = 1.0,   hi = 40,      log = TRUE,  dom = "PhenoAge_Input",   lbl = "WBC (1000/uL)"),
  list(var = "PIL6",       lo = 0.05,  hi = 200,     log = TRUE,  dom = "Inflammation",     lbl = "IL-6 (log pg/mL)"),
  list(var = "PTNFR1",     lo = 100,   hi = 20000,   log = TRUE,  dom = "Inflammation",     lbl = "sTNFR1 (log pg/mL)"),
  list(var = "PIL10",      lo = 0.05,  hi = 100,     log = TRUE,  dom = "Inflammation",     lbl = "IL-10 (log pg/mL)"),
  list(var = "PIL1RA",     lo = 10,    hi = 20000,   log = TRUE,  dom = "Inflammation",     lbl = "IL-1RA (log pg/mL)"),
  list(var = "PTGF_BETA",  lo = 100,   hi = 200000,  log = TRUE,  dom = "Inflammation",     lbl = "TGF-beta1 (log pg/mL)"),
  list(var = "PCMVGE",     lo = 0,     hi = 2000,    log = TRUE,  dom = "Immunosenescence", lbl = "CMV IgG (log1p U/mL)"),
  list(var = "PNTBNPE",    lo = 1,     hi = 25000,   log = TRUE,  dom = "Cardiorenal",      lbl = "NT-proBNP (log pg/mL)"),
  list(var = "PCYSC",      lo = 0.2,   hi = 10,      log = TRUE,  dom = "Cardiorenal",      lbl = "Cystatin C (log mg/L)"),
  list(var = "PIGF1",      lo = 5,     hi = 500,     log = FALSE, dom = "Endocrine",        lbl = "IGF-1 (ng/mL)"),
  list(var = "PDHEASE",    lo = 0.01,  hi = 15,      log = TRUE,  dom = "Endocrine",        lbl = "DHEA-S (log ug/mL)"),
  list(var = "PMTDNACN",   lo = 0.05,  hi = 5.0,     log = TRUE,  dom = "Mitochondrial",    lbl = "mtDNA Copy Num (log)"),
  list(var = "PHCY",       lo = 2,     hi = 80,      log = TRUE,  dom = "Vascular_Metab",   lbl = "Homocysteine (log umol/L)"),
  list(var = "PBDNF",      lo = 500,   hi = 100000,  log = FALSE, dom = "Neurotrophic",     lbl = "BDNF (pg/mL)"),
  list(var = "PCLUSTERIN", lo = 10,    hi = 1000000, log = TRUE,  dom = "Neurodegen",       lbl = "Clusterin (log)")
)

outlier_audit <- data.frame()
for (sp in vbs_clean_specs) {
  if (!(sp$var %in% colnames(vbs_df))) next
  raw_v <- vbs_df[[sp$var]]
  res_c <- clean_biomarker_vec(raw_v, lo_phys = sp$lo, hi_phys = sp$hi, log_tf = sp$log)
  vbs_df[[paste0(sp$var, "_cl")]] <- res_c$raw_clean
  vbs_df[[paste0(sp$var, "_z")]]  <- res_c$z
  outlier_audit <- bind_rows(outlier_audit, data.frame(
    Cohort = "HRS_2016_VBS", Variable = sp$var, Label = sp$lbl, N_Raw = res_c$n_raw,
    Raw_Min = round(suppressWarnings(min(raw_v, na.rm = TRUE)), 3),
    Raw_Med = round(median(raw_v, na.rm = TRUE), 3),
    Raw_Max = round(suppressWarnings(max(raw_v, na.rm = TRUE)), 3),
    Phys_Filtered = res_c$n_phys_drop, Winsorized_1_99 = res_c$n_winsor,
    Log_Transform = sp$log, stringsAsFactors = FALSE
  ))
}

vbs_df$PhenoAge <- calc_levine_phenoage(vbs_df)
ok_pa <- !is.na(vbs_df$PhenoAge) & !is.na(vbs_df$Age_Blood)
vbs_df$PhenoAgeAccel_Yr        <- NA_real_
vbs_df$PhenoAgeAccel_Yr[ok_pa] <- resid(lm(PhenoAge ~ Age_Blood, data = vbs_df[ok_pa, ]))
vbs_df$PhenoAgeAccel_Z         <- as.numeric(scale(vbs_df$PhenoAgeAccel_Yr))
vbs_df$Inflamm_Composite_Z     <- safe_z_rowmeans(as.matrix(vbs_df[, c("PIL6_z", "PTNFR1_z", "PCRP_z", "PIL1RA_z")]))

phenoage_sanity <- data.frame(
  Track         = c("All_VBS_Valid", "Track1_SameWave", "Track2_PosWeight"),
  N_PhenoAge    = c(sum(ok_pa), sum(ok_pa & vbs_df$Same_Wave), sum(ok_pa & !is.na(vbs_df$VBS_Weight_Pos))),
  Mean_ChronAge = round(c(mean(vbs_df$Age_Blood[ok_pa]), mean(vbs_df$Age_Blood[ok_pa & vbs_df$Same_Wave]),
                          mean(vbs_df$Age_Blood[ok_pa & !is.na(vbs_df$VBS_Weight_Pos)])), 3),
  Mean_PhenoAge = round(c(mean(vbs_df$PhenoAge[ok_pa]), mean(vbs_df$PhenoAge[ok_pa & vbs_df$Same_Wave]),
                          mean(vbs_df$PhenoAge[ok_pa & !is.na(vbs_df$VBS_Weight_Pos)])), 3),
  Cor_Pheno_Age = round(c(cor(vbs_df$PhenoAge[ok_pa], vbs_df$Age_Blood[ok_pa]),
                          cor(vbs_df$PhenoAge[ok_pa & vbs_df$Same_Wave], vbs_df$Age_Blood[ok_pa & vbs_df$Same_Wave]),
                          cor(vbs_df$PhenoAge[ok_pa & !is.na(vbs_df$VBS_Weight_Pos)], vbs_df$Age_Blood[ok_pa & !is.na(vbs_df$VBS_Weight_Pos)])), 3),
  stringsAsFactors = FALSE
)

vbs_track1 <- vbs_df %>% filter(Same_Wave) %>% mutate(PT_SD = as.numeric(scale(Pseudotime_Norm)))
vbs_track2 <- vbs_df %>% mutate(PT_SD = as.numeric(scale(Pseudotime_Norm)))

vbs_eval_list <- list(
  list(col = "PhenoAgeAccel_Yr",    lbl = "PhenoAgeAccel (Years)",      dom = "Biological_Aging"),
  list(col = "PhenoAgeAccel_Z",     lbl = "PhenoAgeAccel (Z-score)",    dom = "Biological_Aging"),
  list(col = "Inflamm_Composite_Z", lbl = "Inflammation Composite (Z)", dom = "Inflammation"),
  list(col = "PCRP_z",              lbl = "CRP (log Z)",                dom = "Inflammation"),
  list(col = "PIL6_z",              lbl = "IL-6 (log Z)",               dom = "Inflammation"),
  list(col = "PTNFR1_z",            lbl = "sTNFR1 (log Z)",             dom = "Inflammation"),
  list(col = "PIL10_z",             lbl = "IL-10 (log Z)",              dom = "Inflammation"),
  list(col = "PIL1RA_z",            lbl = "IL-1RA (log Z)",             dom = "Inflammation"),
  list(col = "PTGF_BETA_z",         lbl = "TGF-beta1 (log Z)",          dom = "Inflammation"),
  list(col = "PCMVGE_z",            lbl = "CMV IgG (log1p Z)",          dom = "Immunosenescence"),
  list(col = "PNTBNPE_z",           lbl = "NT-proBNP (log Z)",          dom = "Cardiorenal"),
  list(col = "PCYSC_z",             lbl = "Cystatin C (log Z)",         dom = "Cardiorenal"),
  list(col = "PIGF1_z",             lbl = "IGF-1 (Z)",                  dom = "Endocrine"),
  list(col = "PDHEASE_z",           lbl = "DHEA-S (log Z)",             dom = "Endocrine"),
  list(col = "PMTDNACN_z",          lbl = "mtDNA Copy Num (log Z)",     dom = "Mitochondrial"),
  list(col = "PHCY_z",              lbl = "Homocysteine (log Z)",       dom = "Vascular_Metab"),
  list(col = "PBDNF_z",             lbl = "BDNF (Z)",                   dom = "Neurotrophic"),
  list(col = "PCLUSTERIN_z",        lbl = "Clusterin (log Z)",          dom = "Neurodegen")
)

vbs_t1_main <- data.frame(); vbs_t1_het <- data.frame()
vbs_t2_main <- data.frame(); vbs_t2_het <- data.frame()

for (ev in vbs_eval_list) {
  if (!(ev$col %in% colnames(vbs_track1))) next
  r1 <- run_bio_regression_suite(vbs_track1, ev$col, ev$lbl, ev$dom, "VBS_Weight_Pos", "Fast_Status", "HRS_VBS_Track1_SameWave")
  r2 <- run_bio_regression_suite(vbs_track2, ev$col, ev$lbl, ev$dom, "VBS_Weight_Pos", c("Fast_Status", "Lag_Years"), "HRS_VBS_Track2_AllSample")
  vbs_t1_main <- bind_rows(vbs_t1_main, r1$main); vbs_t1_het <- bind_rows(vbs_t1_het, r1$het)
  vbs_t2_main <- bind_rows(vbs_t2_main, r2$main); vbs_t2_het <- bind_rows(vbs_t2_het, r2$het)
}

vbs_zerowt_sens <- run_bio_regression_suite(vbs_track2, "PhenoAgeAccel_Yr", "PhenoAgeAccel (Years, Incl ZeroWt)",
                                            "Sensitivity", "All_Weight", c("Fast_Status", "Lag_Years"),
                                            "HRS_VBS_Track2_InclZeroWt")$main

# ------------------------------------------------------------------------------
# 4. HRS Dried Blood Spot (DBS) & CHARLS 16-Item Venous Blood Cross-Validation
# ------------------------------------------------------------------------------
cat("  [3/6] Running same-wave HRS DBS and CHARLS 16-item venous blood validations...\n")

# HRS DBS
dbs_first <- hrs_dbs_table %>% filter(has_same_wave_grip) %>% arrange(Subject_ID, wave) %>% group_by(Subject_ID) %>% slice(1) %>% ungroup()
hrs_keyed <- hrs %>% mutate(Subject_ID = as.character(hhidpn), wave_num = zap_num(wave)) %>%
  inner_join(dbs_first %>% dplyr::select(Subject_ID, wave), by = c("Subject_ID", "wave_num" = "wave")) %>%
  group_by(Subject_ID) %>% slice(1) %>% ungroup()

dbs_df <- dbs_first %>%
  inner_join(hrs_keyed %>% transmute(Subject_ID) %>% bind_cols(project_wave_phenotype(hrs_keyed, hrs_preproc),
                                                               compute_wave_rockwood_bundle(hrs_keyed, "HRS")), by = "Subject_ID") %>%
  left_join(hrs_ready %>% transmute(Subject_ID = as.character(hhidpn), ipw_weight = as.numeric(ipw_weight)), by = "Subject_ID")
dbs_df$Age_Blood <- safe_age_vec(dbs_df, "iwendy")
dbs_df <- dbs_df %>% mutate(Sex_Female = ifelse(ragender %in% c(0, 2), 1L, 0L), Wave_Fac = factor(wave),
                            ipw_weight = ifelse(is.na(ipw_weight) | ipw_weight <= 0, 1, ipw_weight),
                            PT_SD = as.numeric(scale(Pseudotime_Norm)))

dbs_clean_specs <- list(
  list(var = "CRP",        lo = 0.01, hi = 100, log = TRUE,  dom = "Inflammation", lbl = "DBS CRP (log Z)"),
  list(var = "Cystatin_C", lo = 0.2,  hi = 10,  log = TRUE,  dom = "Renal",        lbl = "DBS Cystatin C (log Z)"),
  list(var = "HbA1c",      lo = 3.0,  hi = 18,  log = FALSE, dom = "Glycemic",     lbl = "DBS HbA1c (Z)"),
  list(var = "HDL",        lo = 10,   hi = 150, log = FALSE, dom = "Lipid",        lbl = "DBS HDL (Z)"),
  list(var = "TCHO",       lo = 60,   hi = 500, log = FALSE, dom = "Lipid",        lbl = "DBS Total Chol (Z)")
)

for (sp in dbs_clean_specs) {
  raw_v <- dbs_df[[sp$var]]; res_c <- clean_biomarker_vec(raw_v, sp$lo, sp$hi, sp$log)
  dbs_df[[paste0(sp$var, "_cl")]] <- res_c$raw_clean; dbs_df[[paste0(sp$var, "_z")]] <- res_c$z
  outlier_audit <- bind_rows(outlier_audit, data.frame(
    Cohort = "HRS_DBS", Variable = sp$var, Label = sp$lbl, N_Raw = res_c$n_raw,
    Raw_Min = round(suppressWarnings(min(raw_v, na.rm = TRUE)), 3),
    Raw_Med = round(median(raw_v, na.rm = TRUE), 3),
    Raw_Max = round(suppressWarnings(max(raw_v, na.rm = TRUE)), 3),
    Phys_Filtered = res_c$n_phys_drop, Winsorized_1_99 = res_c$n_winsor,
    Log_Transform = sp$log, stringsAsFactors = FALSE
  ))
}
dbs_df$DBS_Composite_Z <- safe_z_rowmeans(cbind(dbs_df$CRP_z, dbs_df$Cystatin_C_z, dbs_df$HbA1c_z, -dbs_df$HDL_z))

dbs_eval_list <- list(
  list(col = "DBS_Composite_Z", lbl = "DBS Dysregulation Composite (Z)", dom = "MultiSystem"),
  list(col = "CRP_z",           lbl = "DBS CRP (log Z)",                 dom = "Inflammation"),
  list(col = "Cystatin_C_z",    lbl = "DBS Cystatin C (log Z)",          dom = "Renal"),
  list(col = "HbA1c_z",         lbl = "DBS HbA1c (Z)",                   dom = "Glycemic"),
  list(col = "HDL_z",           lbl = "DBS HDL (Z)",                     dom = "Lipid"),
  list(col = "TCHO_z",          lbl = "DBS Total Chol (Z)",              dom = "Lipid")
)

dbs_main <- data.frame(); dbs_het <- data.frame()
for (ev in dbs_eval_list) {
  rd <- run_bio_regression_suite(dbs_df, ev$col, ev$lbl, ev$dom, "ipw_weight", "Wave_Fac", "HRS_DBS_SameWave")
  dbs_main <- bind_rows(dbs_main, rd$main); dbs_het <- bind_rows(dbs_het, rd$het)
}

# CHARLS 16-Item Venous Blood Panel (individual markers evaluated by biological domain)
ch_first <- charls_bio_table %>% filter(has_same_wave_grip) %>% arrange(Subject_ID, wave) %>% group_by(Subject_ID) %>% slice(1) %>% ungroup()
ch_keyed <- charls %>% mutate(Subject_ID = as.character(ID), wave_num = zap_num(wave)) %>%
  inner_join(ch_first %>% dplyr::select(Subject_ID, wave), by = c("Subject_ID", "wave_num" = "wave")) %>%
  group_by(Subject_ID) %>% slice(1) %>% ungroup()

ch_df <- ch_first %>%
  inner_join(ch_keyed %>% transmute(Subject_ID) %>% bind_cols(project_wave_phenotype(ch_keyed, charls_preproc),
                                                              compute_wave_rockwood_bundle(ch_keyed, "CHARLS")), by = "Subject_ID") %>%
  left_join(charls_ready %>% transmute(Subject_ID = as.character(ID), ipw_base = as.numeric(ipw_weight)), by = "Subject_ID")
ch_df$Age_Blood <- safe_age_vec(ch_df, "iwy")
ch_df <- ch_df %>% mutate(
  Sex_Female   = ifelse(ragender %in% c(0, 2), 1L, 0L),
  Wave_Fac     = factor(wave),
  Fast_Status  = factor(case_when(bl_fasting == 1 ~ "Fasting", bl_fasting == 0 ~ "NonFasting", TRUE ~ "Unknown")),
  Blood_Wt_Pos = ifelse(!is.na(bloodweight) & bloodweight > 0, bloodweight, NA_real_),
  PT_SD        = as.numeric(scale(Pseudotime_Norm))
)

ch_clean_specs <- list(
  list(var = "bl_crp",   lo = 0.01, hi = 100,  log = TRUE,  dom = "Inflammation", lbl = "CRP (log Z)"),
  list(var = "bl_wbc",   lo = 1.0,  hi = 40,   log = TRUE,  dom = "Inflammation", lbl = "WBC (log Z)"),
  list(var = "bl_cysc",  lo = 0.2,  hi = 10,   log = TRUE,  dom = "Renal",        lbl = "Cystatin C (log Z)"),
  list(var = "bl_crea",  lo = 0.2,  hi = 10,   log = TRUE,  dom = "Renal",        lbl = "Creatinine (log Z)"),
  list(var = "bl_bun",   lo = 2.0,  hi = 80,   log = TRUE,  dom = "Renal",        lbl = "BUN (log Z)"),
  list(var = "bl_hbalc", lo = 3.0,  hi = 18,   log = FALSE, dom = "Glycemic",     lbl = "HbA1c (Z)"),
  list(var = "bl_glu",   lo = 40,   hi = 500,  log = TRUE,  dom = "Glycemic",     lbl = "Glucose (log Z)"),
  list(var = "bl_hgb",   lo = 5.0,  hi = 24,   log = FALSE, dom = "Hematologic",  lbl = "Hemoglobin (Z)"),
  list(var = "bl_hct",   lo = 15,   hi = 70,   log = FALSE, dom = "Hematologic",  lbl = "Hematocrit (Z)"),
  list(var = "bl_mcv",   lo = 55,   hi = 130,  log = FALSE, dom = "Hematologic",  lbl = "MCV (Z)"),
  list(var = "bl_plt",   lo = 20,   hi = 1000, log = FALSE, dom = "Hematologic",  lbl = "Platelets (Z)"),
  list(var = "bl_cho",   lo = 60,   hi = 500,  log = FALSE, dom = "Lipid",        lbl = "Total Chol (Z)"),
  list(var = "bl_tg",    lo = 15,   hi = 1200, log = TRUE,  dom = "Lipid",        lbl = "Triglycerides (log Z)"),
  list(var = "bl_hdl",   lo = 10,   hi = 150,  log = FALSE, dom = "Lipid",        lbl = "HDL (Z)"),
  list(var = "bl_ldl",   lo = 15,   hi = 350,  log = FALSE, dom = "Lipid",        lbl = "LDL (Z)"),
  list(var = "bl_ua",    lo = 1.0,  hi = 14,   log = FALSE, dom = "Metabolic",    lbl = "Uric Acid (Z)")
)

for (sp in ch_clean_specs) {
  raw_v <- ch_df[[sp$var]]; res_c <- clean_biomarker_vec(raw_v, sp$lo, sp$hi, sp$log)
  ch_df[[paste0(sp$var, "_cl")]] <- res_c$raw_clean; ch_df[[paste0(sp$var, "_z")]] <- res_c$z
  outlier_audit <- bind_rows(outlier_audit, data.frame(
    Cohort = "CHARLS_Blood16", Variable = sp$var, Label = sp$lbl, N_Raw = res_c$n_raw,
    Raw_Min = round(suppressWarnings(min(raw_v, na.rm = TRUE)), 3),
    Raw_Med = round(median(raw_v, na.rm = TRUE), 3),
    Raw_Max = round(suppressWarnings(max(raw_v, na.rm = TRUE)), 3),
    Phys_Filtered = res_c$n_phys_drop, Winsorized_1_99 = res_c$n_winsor,
    Log_Transform = sp$log, stringsAsFactors = FALSE
  ))
}

ch_eval_list <- lapply(ch_clean_specs, function(sp) list(col = paste0(sp$var, "_z"), lbl = sp$lbl, dom = sp$dom))
ch_main <- data.frame(); ch_het <- data.frame()
for (ev in ch_eval_list) {
  rc <- run_bio_regression_suite(ch_df, ev$col, ev$lbl, ev$dom, "Blood_Wt_Pos", c("Fast_Status", "Wave_Fac"), "CHARLS_Blood16_SameWave")
  ch_main <- bind_rows(ch_main, rc$main); ch_het <- bind_rows(ch_het, rc$het)
}

bio_main_all <- bind_rows(vbs_t1_main, vbs_t2_main, dbs_main, ch_main) %>%
  group_by(Panel, Model) %>%
  mutate(Q_S2 = p.adjust(P_S2, method = "BH"), Q_S3 = p.adjust(P_S3, method = "BH"),
         Q_S4 = p.adjust(P_S4, method = "BH"), Q_PT = p.adjust(P_PT, method = "BH")) %>% ungroup()

bio_het_all <- bind_rows(vbs_t1_het, vbs_t2_het, dbs_het, ch_het) %>%
  group_by(Panel, Model) %>%
  mutate(Q_43 = p.adjust(P_43, method = "BH"), Q_23 = p.adjust(P_23, method = "BH")) %>% ungroup()

# ------------------------------------------------------------------------------
# 5. Component Substitution Audit, FI-Stratified Heterogeneity & Descriptives
# ------------------------------------------------------------------------------
cat("  [4/6] Running component substitution audit and FI-stratified branch contrasts...\n")

audit_component_substitution <- function(df, weight_col, cohort_lbl) {
  df %>%
    filter(!is.na(Rockwood_FI), !is.na(.data[[weight_col]]), .data[[weight_col]] > 0) %>%
    mutate(FI_Tertile = factor(ntile(Rockwood_FI, 3), levels = 1:3, labels = c("T1_Low", "T2_Medium", "T3_High"))) %>%
    filter(FI_Tertile %in% c("T2_Medium", "T3_High")) %>%
    group_by(FI_Tertile, State) %>%
    summarise(
      Cohort         = cohort_lbl, N = n(),
      Mean_Age       = round(weighted.mean(Age_Blood,             .data[[weight_col]], na.rm = TRUE), 1),
      Mean_Rock38    = round(weighted.mean(Rockwood_FI,           .data[[weight_col]], na.rm = TRUE), 3),
      Mean_RockNoDis = round(weighted.mean(Rockwood_FI_NoDisease, .data[[weight_col]], na.rm = TRUE), 3),
      Mean_ADL5      = round(weighted.mean(Wave_ADL5,             .data[[weight_col]], na.rm = TRUE), 2),
      Mean_DisCount  = round(weighted.mean(Wave_DisCount,         .data[[weight_col]], na.rm = TRUE), 2),
      Diabetes_Pct   = round(weighted.mean(Wave_Diabe,            .data[[weight_col]], na.rm = TRUE) * 100, 1),
      HeartDis_Pct   = round(weighted.mean(Wave_Hearte,           .data[[weight_col]], na.rm = TRUE) * 100, 1),
      Hibpe_Pct      = round(weighted.mean(Wave_Hibpe,            .data[[weight_col]], na.rm = TRUE) * 100, 1),
      .groups = "drop"
    ) %>%
    dplyr::select(Cohort, FI_Tertile, State, N, Mean_Age, Mean_Rock38, Mean_RockNoDis,
                  Mean_ADL5, Mean_DisCount, Diabetes_Pct, HeartDis_Pct, Hibpe_Pct)
}

comp_subst_audit <- bind_rows(
  audit_component_substitution(vbs_track2, "VBS_Weight_Pos", "HRS_VBS_Track2"),
  audit_component_substitution(dbs_df,     "ipw_weight",     "HRS_DBS"),
  audit_component_substitution(ch_df,      "Blood_Wt_Pos",   "CHARLS_Blood16")
)

run_fi_stratified_het <- function(df, eval_items, weight_col, extra_covs, panel_name) {
  d_ok <- df %>% filter(!is.na(Rockwood_FI), !is.na(.data[[weight_col]]), .data[[weight_col]] > 0)
  q67  <- quantile(d_ok$Rockwood_FI, probs = 2 / 3, na.rm = TRUE)
  d_ok$FI_Group <- ifelse(d_ok$Rockwood_FI <= q67, "Low_Med_FI (T1-T2)", "High_FI (T3)")
  res_list <- list()
  for (fg in c("Low_Med_FI (T1-T2)", "High_FI (T3)")) {
    ds <- d_ok %>% filter(FI_Group == fg)
    for (ev in eval_items) {
      if (!(ev$col %in% colnames(ds))) next
      rh <- run_bio_regression_suite(ds, ev$col, ev$lbl, ev$dom, weight_col, extra_covs,
                                     paste0(panel_name, " | ", fg), c("M3b_Plus_RockNoDis", "M3_Plus_Rock38"))
      if (nrow(rh$het) > 0 && nrow(rh$main) > 0) {
        res_list[[length(res_list) + 1]] <- left_join(rh$het %>% mutate(FI_Stratum = fg),
                                                      rh$main %>% dplyr::select(Model, Beta_S3, P_S3, Beta_S4, P_S4), by = "Model")
      }
    }
  }
  bind_rows(res_list)
}

vbs_key_het <- Filter(function(x) x$col %in% c("PhenoAgeAccel_Yr", "Inflamm_Composite_Z", "PCRP_z", "PIL6_z",
                                               "PTNFR1_z", "PIL10_z", "PIL1RA_z", "PCMVGE_z", "PNTBNPE_z",
                                               "PCYSC_z", "PIGF1_z", "PDHEASE_z", "PMTDNACN_z", "PHCY_z",
                                               "PBDNF_z", "PCLUSTERIN_z"), vbs_eval_list)
ch_key_het  <- Filter(function(x) x$col %in% c("bl_crp_z", "bl_wbc_z", "bl_cysc_z", "bl_crea_z", "bl_hbalc_z",
                                               "bl_glu_z", "bl_hgb_z", "bl_cho_z", "bl_tg_z", "bl_hdl_z",
                                               "bl_ldl_z", "bl_ua_z"), ch_eval_list)

strata_het_all <- bind_rows(
  run_fi_stratified_het(vbs_track1, vbs_key_het,   "VBS_Weight_Pos", "Fast_Status",                 "HRS_VBS_T1"),
  run_fi_stratified_het(vbs_track2, vbs_key_het,   "VBS_Weight_Pos", c("Fast_Status", "Lag_Years"), "HRS_VBS_T2"),
  run_fi_stratified_het(dbs_df,     dbs_eval_list, "ipw_weight",     "Wave_Fac",                    "HRS_DBS"),
  run_fi_stratified_het(ch_df,      ch_key_het,    "Blood_Wt_Pos",   c("Fast_Status", "Wave_Fac"),  "CHARLS")
) %>% group_by(Panel, Model) %>% mutate(Q_43 = p.adjust(P_43, method = "BH"), Q_23 = p.adjust(P_23, method = "BH")) %>% ungroup()

# Weighted means +/- SD across States 1-4 in raw physiological units
wmean_sd_str <- function(x, w) {
  ok <- !is.na(x) & !is.na(w) & w > 0; if (sum(ok) < 5) return("NA")
  m <- weighted.mean(x[ok], w[ok]); s <- sqrt(sum(w[ok] * (x[ok] - m)^2) / sum(w[ok]))
  sprintf("%.2f +/- %.2f", m, s)
}

build_state_desc <- function(df, vars_map, weight_col, cohort_lbl) {
  d_ok <- df %>% filter(!is.na(.data[[weight_col]]), .data[[weight_col]] > 0)
  bind_rows(lapply(names(vars_map), function(v) {
    row <- data.frame(Cohort = cohort_lbl, Biomarker = vars_map[[v]], stringsAsFactors = FALSE)
    for (st in c("1", "2", "3", "4")) {
      ds <- d_ok %>% filter(as.character(State) == st)
      row[[paste0("State_", st)]] <- wmean_sd_str(ds[[v]], ds[[weight_col]])
    }
    row
  }))
}

state_bio_desc <- bind_rows(
  build_state_desc(vbs_track1, c(PhenoAgeAccel_Yr = "PhenoAgeAccel (yrs)", PCRP_cl = "CRP (mg/L)", PIL6_cl = "IL-6 (pg/mL)",
                                 PTNFR1_cl = "sTNFR1 (pg/mL)", PNTBNPE_cl = "NT-proBNP (pg/mL)", PCYSC_cl = "Cystatin C (mg/L)",
                                 PIGF1_cl = "IGF-1 (ng/mL)", PDHEASE_cl = "DHEA-S (ug/mL)"), "VBS_Weight_Pos", "HRS_VBS_Track1"),
  build_state_desc(vbs_track2, c(PhenoAgeAccel_Yr = "PhenoAgeAccel (yrs)", PCRP_cl = "CRP (mg/L)", PIL6_cl = "IL-6 (pg/mL)",
                                 PTNFR1_cl = "sTNFR1 (pg/mL)", PNTBNPE_cl = "NT-proBNP (pg/mL)", PCYSC_cl = "Cystatin C (mg/L)",
                                 PMTDNACN_cl = "mtDNAcn", PHCY_cl = "Homocysteine (umol/L)", PBDNF_cl = "BDNF (pg/mL)"), "VBS_Weight_Pos", "HRS_VBS_Track2"),
  build_state_desc(dbs_df, c(CRP_cl = "DBS CRP (mg/L)", Cystatin_C_cl = "DBS Cystatin C (mg/L)", HbA1c_cl = "DBS HbA1c (%)",
                             HDL_cl = "DBS HDL (mg/dL)", TCHO_cl = "DBS TCHO (mg/dL)"), "ipw_weight", "HRS_DBS"),
  build_state_desc(ch_df, c(bl_crp_cl = "CRP (mg/L)", bl_cysc_cl = "Cystatin C (mg/L)", bl_hbalc_cl = "HbA1c (%)",
                            bl_glu_cl = "Glucose (mg/dL)", bl_hgb_cl = "Hemoglobin (g/dL)", bl_wbc_cl = "WBC (10^9/L)",
                            bl_hdl_cl = "HDL (mg/dL)", bl_ua_cl = "Uric Acid (mg/dL)"), "Blood_Wt_Pos", "CHARLS_Blood16")
)

# ------------------------------------------------------------------------------
# 6. Publication-Grade Biomarker Figures (Numeric Heatmap Cells; Clean Legends)
# ------------------------------------------------------------------------------
cat("  [5/6] Generating 3 publication-grade PDF biomarker figures...\n")

recode_mod4 <- function(x, m1_label = "M1: Age+Sex+Fast") {
  factor(recode(x, "M1_Base" = m1_label, "M2_Plus_FI19" = "M2: +19-item FI",
                "M3b_Plus_RockNoDis" = "M3b: +No-Disease FI", "M3_Plus_Rock38" = "M3: +Full 38-item FI"),
         levels = c(m1_label, "M2: +19-item FI", "M3b: +No-Disease FI", "M3: +Full 38-item FI"))
}

# Figure 5A: HRS 2016 VBS PhenoAgeAccel & 17-pathway heatmap
pa_plot_df <- bio_main_all %>%
  filter(Panel %in% c("HRS_VBS_Track1_SameWave", "HRS_VBS_Track2_AllSample"), Biomarker == "PhenoAgeAccel (Years)") %>%
  dplyr::select(Panel, Model, Beta_S2, LO_S2, HI_S2, Beta_S3, LO_S3, HI_S3, Beta_S4, LO_S4, HI_S4) %>%
  pivot_longer(cols = -c(Panel, Model), names_to = c(".value", "St"), names_pattern = "(Beta|LO|HI)_(S[234])") %>%
  mutate(State_Label = recode(St, S2 = "State 2", S3 = "State 3", S4 = "State 4"),
         Track_Lbl   = ifelse(grepl("Track1", Panel), "Track 1: Same-Wave (N=3,908)", "Track 2: Full VBS (N=8,649)"),
         Mod_Lbl     = recode_mod4(Model))

p_pa <- ggplot(pa_plot_df, aes(x = State_Label, y = Beta, ymin = LO, ymax = HI, color = State_Label, shape = Mod_Lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey55") +
  geom_pointrange(position = position_dodge(width = 0.58), size = 0.52, linewidth = 0.72) +
  scale_color_manual(values = pub_state_colors[c("State 2", "State 3", "State 4")], guide = "none") +
  scale_shape_manual(values = c(16, 17, 15, 1)) +
  facet_wrap(~ Track_Lbl) + theme_minimal(base_size = 11) +
  labs(title = "A. Levine PhenoAge Acceleration Across Manifold States (vs. State 1)",
       subtitle = "Sequential adjustment separating functional severity (M2/M3b) from chronic-disease substitution (M3)",
       x = NULL, y = "Adjusted PhenoAgeAccel Difference (Years, 95% CI)", shape = "Adjustment") +
  theme(plot.title = element_text(face = "bold", size = 11.5), strip.text = element_text(face = "bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6), legend.position = "bottom")

vbs_bm_ord <- sapply(Filter(function(x) x$col != "PhenoAgeAccel_Yr", vbs_eval_list), `[[`, "lbl")
vbs_hm_df  <- bio_main_all %>%
  filter(Panel == "HRS_VBS_Track2_AllSample", Biomarker != "PhenoAgeAccel (Years)") %>%
  dplyr::select(Model, Biomarker, Beta_S2, Beta_S3, Beta_S4) %>%
  pivot_longer(cols = c(Beta_S2, Beta_S3, Beta_S4), names_to = "St", values_to = "Beta") %>%
  mutate(State_Label = factor(recode(St, Beta_S2 = "S2", Beta_S3 = "S3", Beta_S4 = "S4"), levels = c("S2", "S3", "S4")),
         Mod_Lbl     = recode_mod4(Model),
         Biomarker   = factor(Biomarker, levels = rev(vbs_bm_ord)))

p_vbs_hm <- ggplot(vbs_hm_df, aes(x = State_Label, y = Biomarker, fill = Beta)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%+.2f", Beta)), size = 2.75, fontface = "bold") +
  scale_fill_gradient2(low = "#332288", mid = "white", high = "#CC3311", midpoint = 0,
                       limits = c(-0.6, 0.8), oob = scales::squish, name = "Std. Beta (SD)") +
  facet_wrap(~ Mod_Lbl, nrow = 1) + theme_minimal(base_size = 10.5) +
  labs(title = "B. HRS 2016 VBS Multi-Pathway Biomarker Signatures (Full Sample, Ref: State 1)", x = NULL, y = NULL) +
  theme(plot.title = element_text(face = "bold", size = 11), strip.text = element_text(face = "bold", size = 9.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6), panel.grid = element_blank())

ggsave(file.path(out_dir, "Panel_05_1_HRS_VBS_PhenoAge_and_Pathways.pdf"),
       plot = (p_pa / p_vbs_hm) + plot_layout(heights = c(1.05, 2.25)), width = 14.5, height = 11.8, device = cairo_pdf)

# Figure 5B: HRS DBS & CHARLS 16-item venous blood cross-validation
build_cohort_hm <- function(panel_key, bm_order, title_txt, m1_lbl) {
  d_hm <- bio_main_all %>%
    filter(Panel == panel_key) %>%
    dplyr::select(Model, Biomarker, Beta_S2, Beta_S3, Beta_S4) %>%
    pivot_longer(cols = c(Beta_S2, Beta_S3, Beta_S4), names_to = "St", values_to = "Beta") %>%
    mutate(State_Label = factor(recode(St, Beta_S2 = "S2", Beta_S3 = "S3", Beta_S4 = "S4"), levels = c("S2", "S3", "S4")),
           Mod_Lbl     = recode_mod4(Model, m1_label = m1_lbl),
           Biomarker   = factor(Biomarker, levels = rev(bm_order)))
  ggplot(d_hm, aes(x = State_Label, y = Biomarker, fill = Beta)) +
    geom_tile(color = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%+.2f", Beta)), size = 2.75, fontface = "bold") +
    scale_fill_gradient2(low = "#332288", mid = "white", high = "#CC3311", midpoint = 0,
                         limits = c(-0.45, 0.65), oob = scales::squish, name = "Std. Beta (SD)") +
    facet_wrap(~ Mod_Lbl, nrow = 1) + theme_minimal(base_size = 10.5) +
    labs(title = title_txt, x = NULL, y = NULL) +
    theme(plot.title = element_text(face = "bold", size = 11), strip.text = element_text(face = "bold", size = 9.5),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6), panel.grid = element_blank())
}

dbs_bm_ord <- sapply(dbs_eval_list, `[[`, "lbl")
ch_bm_ord  <- sapply(ch_eval_list,  `[[`, "lbl")
fig_3b2 <- (build_cohort_hm("HRS_DBS_SameWave", dbs_bm_ord, "A. HRS Dried Blood Spot (Same-Wave, N=19,252-21,847)", "M1: Base Covariates") /
              build_cohort_hm("CHARLS_Blood16_SameWave", ch_bm_ord, "B. CHARLS 16-Item Venous Blood Panel (Same-Wave, N=11,565-15,991)", "M1: Age+Sex+Fast")) +
  plot_layout(heights = c(1.0, 2.35), guides = "collect") +
  plot_annotation(title = "Cross-National Same-Wave Blood Biomarker Validation: HRS DBS & CHARLS Blood16",
                  subtitle = "Reference: State 1 | Weighted HC1 robust linear regression",
                  theme = theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5),
                                plot.subtitle = element_text(size = 10, hjust = 0.5)))
ggsave(file.path(out_dir, "Panel_05_2_CrossNational_HRS_CHARLS_Biomarkers.pdf"),
       plot = fig_3b2, width = 14.5, height = 11.2, device = cairo_pdf)

# Figure 5C: Direct State 4 vs. State 3 molecular branch contrast
het_plot_df <- bio_het_all %>%
  filter(Panel %in% c("HRS_VBS_Track2_AllSample", "HRS_DBS_SameWave", "CHARLS_Blood16_SameWave"),
         Model %in% c("M2_Plus_FI19", "M3b_Plus_RockNoDis", "M3_Plus_Rock38"),
         Biomarker != "PhenoAgeAccel (Years)", !is.na(Diff_S4_vs_S3)) %>%
  mutate(
    Cohort_Lbl = factor(recode(Panel, "HRS_VBS_Track2_AllSample" = "HRS 2016 VBS (Full)",
                               "HRS_DBS_SameWave" = "HRS DBS (Same-Wave)",
                               "CHARLS_Blood16_SameWave" = "CHARLS Blood16 (Same-Wave)"),
                        levels = c("HRS 2016 VBS (Full)", "HRS DBS (Same-Wave)", "CHARLS Blood16 (Same-Wave)")),
    Mod_Lbl    = factor(recode(Model, "M2_Plus_FI19" = "M2: +19-item FI",
                               "M3b_Plus_RockNoDis" = "M3b: +No-Disease FI",
                               "M3_Plus_Rock38" = "M3: +Full 38-item FI"),
                        levels = c("M2: +19-item FI", "M3b: +No-Disease FI", "M3: +Full 38-item FI")),
    Sig_Flag   = factor(ifelse(Q_43 < 0.05, "FDR < 0.05", "FDR >= 0.05"), levels = c("FDR < 0.05", "FDR >= 0.05")),
    Biomarker  = factor(Biomarker, levels = rev(unique(c(vbs_bm_ord, dbs_bm_ord, ch_bm_ord))))
  )

fig_3b3 <- ggplot(het_plot_df, aes(x = Diff_S4_vs_S3, y = Biomarker, xmin = LO_43, xmax = HI_43,
                                   color = Mod_Lbl, shape = Sig_Flag)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(position = position_dodge(width = 0.62), height = 0, linewidth = 0.55) +
  geom_point(position = position_dodge(width = 0.62), size = 2.0) +
  scale_color_manual(values = c("M2: +19-item FI" = "#44AA99", "M3b: +No-Disease FI" = "#C99700", "M3: +Full 38-item FI" = "#CC3311")) +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 1)) +
  facet_wrap(~ Cohort_Lbl, scales = "free_y", nrow = 1) + theme_minimal(base_size = 10.5) +
  labs(title = "Direct Molecular Branch Contrast: State 4 (ADL-Disabled) vs. State 3 (Sarcopenic-Cognitive)",
       subtitle = "Positive = Higher in State 4; Negative = Higher in State 3 | Comparing M2, M3b & M3",
       x = "Adjusted Difference in Standardized Biomarker (SD, 95% CI)", y = NULL,
       color = "FI Adjustment", shape = "BH-FDR") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
        plot.subtitle = element_text(hjust = 0.5, size = 9.5),
        strip.text = element_text(face = "bold", size = 10.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        legend.position = "bottom", legend.box = "horizontal", legend.spacing.x = unit(0.6, "cm"),
        legend.box.margin = margin(t = 8, b = 4))
ggsave(file.path(out_dir, "Panel_05_3_Branch_Heterogeneity_State4_vs_State3.pdf"),
       plot = fig_3b3, width = 16.5, height = 9.0, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 7. Save Assets & Export Audit/Regression CSV Tables
# ------------------------------------------------------------------------------
cat("  [6/6] Saving biomarker assets and CSV tables...\n")
save(
  hrs_preproc, charls_preproc, outlier_audit, phenoage_sanity, comp_subst_audit,
  vbs_track1, vbs_track2, dbs_df, ch_df,
  bio_main_all, bio_het_all, vbs_zerowt_sens, strata_het_all, state_bio_desc,
  file = file.path(out_dir, "Phase3B_Biomarker_Validation_Assets.RData")
)

write.csv(outlier_audit,    file.path(out_dir, "Table_05_0A_Outlier_Winsor_Audit.csv"),           row.names = FALSE)
write.csv(phenoage_sanity,  file.path(out_dir, "Table_05_0B_PhenoAge_Sanity_Check.csv"),          row.names = FALSE)
write.csv(comp_subst_audit, file.path(out_dir, "Table_05_0C_Component_Substitution_Audit.csv"),   row.names = FALSE)
write.csv(bio_main_all,     file.path(out_dir, "Table_05_1_AllCohorts_Main_Regressions.csv"),     row.names = FALSE)
write.csv(bio_het_all,      file.path(out_dir, "Table_05_2_Branch_Heterogeneity_FullSample.csv"), row.names = FALSE)
write.csv(strata_het_all,   file.path(out_dir, "Table_05_3_Branch_Heterogeneity_By_FI_Strata.csv"), row.names = FALSE)
write.csv(vbs_zerowt_sens,  file.path(out_dir, "Table_05_4_HRS_VBS_ZeroWeight_Sensitivity.csv"),  row.names = FALSE)
write.csv(state_bio_desc,   file.path(out_dir, "Table_05_5_State_Weighted_Means_SD.csv"),         row.names = FALSE)

cat("[Script 05] Completed successfully. All assets saved to results/05_biomarker_validation/.\n")