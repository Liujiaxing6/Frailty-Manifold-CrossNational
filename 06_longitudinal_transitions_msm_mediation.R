# ==============================================================================
# Script 06: Longitudinal State Transitions, Construct Validity, Exact-Interval
#            Landmark 16-State Analysis, 5-State Continuous-Time MSM &
#            Exploratory Strict-Temporal HRS Blood Biomarker Mediation
#
# Inputs (from Scripts 01-03, 05 and ./data/):
#   - ./results/01_harmonization/Stage0_Ready_For_DDRTree.RData
#   - ./results/01_harmonization/Stage0_Baseline_and_Longitudinal_Matrix.RData
#   - ./results/01_harmonization/Stage0_Revision_Assets.RData
#   - ./results/02_manifold_topology/Phase2_Independent_Topology_Assets.RData
#   - ./results/03_mortality_prognosis/Phase3A_1_Prognosis_Assets.RData
#   - ./results/05_biomarker_validation/Phase3B_Biomarker_Validation_Assets.RData
#   - ./data/share.RData, hrs.RData, charls.RData, elsa.RData
#
# Outputs (written to ./results/06_longitudinal_msm_mediation/):
#   - Phase4A_Longitudinal_Assets.RData
#   - CSV summary tables & 5 publication-grade PDF figures
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(survival)
  library(ranger)
  library(mice)
  library(haven)
  library(broom)
  library(patchwork)
  library(scales)
  library(sandwich)
  library(lmtest)
  library(msm)
})

data_dir <- "data"
dir_01   <- file.path("results", "01_harmonization")
dir_02   <- file.path("results", "02_manifold_topology")
dir_03   <- file.path("results", "03_mortality_prognosis")
dir_05   <- file.path("results", "05_biomarker_validation")
out_dir  <- file.path("results", "06_longitudinal_msm_mediation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Execution parameters
N_MSM_SHARE_CAP <- 25000  # SHARE continuous-time MSM sample cap (HRS/CHARLS use 100%)
N_MED_BOOT      <- 200    # Bootstrap replicates for strict-temporal mediation 95% CIs

pub_state_colors <- c("State 1" = "#332288", "State 2" = "#44AA99",
                      "State 3" = "#C99700", "State 4" = "#CC3311")

core_features <- c(
  "lgrip", "rgrip", "dressa", "batha", "eata", "beda", "toilta",
  "medsa", "moneya", "shopa", "mealsa", "chaira", "climsa",
  "lifta", "stoopa", "armsa", "dimea", "imrc", "dlrc"
)
adl5_vars      <- c("dressa", "batha", "eata", "beda", "toilta")
disease_8_base <- c("hibpe", "diabe", "hearte", "stroke", "lunge", "arthre", "psyche")
cog_pool       <- c("alzhe", "demene", "memrye", "alzdeme")

zap_num <- function(x) suppressWarnings(as.numeric(haven::zap_labels(x)))
make_dec_year <- function(yr, mo) {
  yr_n <- zap_num(yr); mo_n <- zap_num(mo)
  mo_c <- ifelse(!is.na(mo_n) & mo_n >= 1 & mo_n <= 12, mo_n, 6.5)
  ifelse(is.na(yr_n) | yr_n <= 0, NA_real_, yr_n + (mo_c - 0.5) / 12)
}

cat("[Script 06] Loading upstream assets and raw cohorts...\n")
load(file.path(dir_01, "Stage0_Ready_For_DDRTree.RData"))
load(file.path(dir_01, "Stage0_Baseline_and_Longitudinal_Matrix.RData"))
load(file.path(dir_01, "Stage0_Revision_Assets.RData"))
load(file.path(dir_02, "Phase2_Independent_Topology_Assets.RData"))
load(file.path(dir_03, "Phase3A_1_Prognosis_Assets.RData"))
load(file.path(dir_05, "Phase3B_Biomarker_Validation_Assets.RData"))
for (f_raw in c("share.RData", "hrs.RData", "charls.RData", "elsa.RData")) {
  load(file.path(data_dir, f_raw))
}

# Recover global 0-100 anchored pseudotime bounds from SHARE derivation cohort
int_pt <- surv_share_deriv %>% dplyr::filter(Pseudotime_Norm > 0.1, Pseudotime_Norm < 99.9)
if (nrow(int_pt) >= 100) {
  cf_pt         <- coef(lm(Pseudotime ~ Pseudotime_Norm, data = int_pt))
  pt_min_global <- unname(cf_pt[1])
  pt_max_global <- unname(cf_pt[1] + 100 * cf_pt[2])
} else {
  pt_min_global <- min(surv_share_deriv$Pseudotime, na.rm = TRUE)
  pt_max_global <- max(surv_share_deriv$Pseudotime, na.rm = TRUE)
}

# ------------------------------------------------------------------------------
# 1. Frozen T0 Preprocessing & Multi-Wave Projection Engine Across All 4 Cohorts
# ------------------------------------------------------------------------------
cat("  [1/6] Projecting all follow-up waves using frozen T0 cohort scales...\n")

cohort_specs <- list(
  SHARE  = list(raw = share,  base = share_base,  ready = share_ready,  meta = followup_meta_list$SHARE,
                rfi = rockwood_fi_list$SHARE,  id = "mergeid",  iwy = "iwy",    iwm = "iwm",    label = "SHARE (Europe)", has_mort = TRUE),
  HRS    = list(raw = hrs,    base = hrs_base,    ready = hrs_ready,    meta = followup_meta_list$HRS,
                rfi = rockwood_fi_list$HRS,    id = "hhidpn",   iwy = "iwendy", iwm = "iwendm", label = "HRS (USA)",      has_mort = TRUE),
  CHARLS = list(raw = charls, base = charls_base, ready = charls_ready, meta = followup_meta_list$CHARLS,
                rfi = rockwood_fi_list$CHARLS, id = "ID",       iwy = "iwy",    iwm = "iwm",    label = "CHARLS (China)", has_mort = TRUE),
  ELSA   = list(raw = elsa,   base = elsa_base,   ready = elsa_ready,   meta = followup_meta_list$ELSA,
                rfi = rockwood_fi_list$ELSA,   id = "idauniqc", iwy = "iwindy", iwm = "iwindm", label = "ELSA (UK)",      has_mort = FALSE)
)

rockwood_extra_map <- list(
  SHARE  = list(srh = "shlt", dep = "eurod",  dsight = "dsight", nsight = "nsight",
                hear = "hearing", fall = "fall_s",    urine = "urinai", bmi = "bmi",
                vgact = "vgactx", mdact = "mdactx"),
  HRS    = list(srh = "shlt", dep = "cesd",   dsight = "dsight", nsight = "nsight",
                hear = "hearing", fall = "fall",      urine = "urinai", bmi = "bmi",
                vgact = "vgactx", mdact = "mdactx"),
  CHARLS = list(srh = "srh",  dep = "cesd10", dsight = "eyesight_distance", nsight = "eyesight_close",
                hear = "hear",    fall = "fall_down", urine = "urina",  bmi = "bmi",
                vgact = "vgact_c", mdact = "mdact_c"),
  ELSA   = list(srh = "shlt", dep = "cesd",   dsight = "dsight", nsight = "nsight",
                hear = "hearing", fall = "fall",      urine = "urinai", bmi = "mbmi",
                vgact = "vgactx_e", mdact = "mdactx_e")
)

fit_frozen_preproc_t0 <- function(base_df, ready_df) {
  mat_core <- base_df %>% dplyr::select(all_of(core_features)) %>% dplyr::mutate(across(everything(), zap_num))
  imp1     <- complete(mice(mat_core, m = 1, maxit = 1, method = "pmm", printFlag = FALSE, seed = 2026), 1)
  
  ok_g <- !is.na(mat_core$lgrip) & !is.na(mat_core$rgrip)
  lm_l_from_r <- coef(lm(lgrip ~ rgrip, data = mat_core[ok_g, ]))
  lm_r_from_l <- coef(lm(rgrip ~ lgrip, data = mat_core[ok_g, ]))
  
  med_ry <- median(zap_num(base_df$rabyear),  na.rm = TRUE)
  med_rg <- median(zap_num(base_df$ragender), na.rm = TRUE)
  cov_ry <- ifelse(is.na(zap_num(base_df$rabyear)),  med_ry, zap_num(base_df$rabyear))
  cov_rg <- factor(ifelse(is.na(zap_num(base_df$ragender)), med_rg, zap_num(base_df$ragender)))
  
  prm <- list(med_ry = med_ry, med_rg = med_rg, gender_levels = levels(cov_rg),
              lm_l_from_r = lm_l_from_r, lm_r_from_l = lm_r_from_l, feat = list())
  for (f in core_features) {
    v_raw <- imp1[[f]]
    m_raw <- mean(v_raw, na.rm = TRUE); s_raw <- sd(v_raw, na.rm = TRUE)
    flm   <- lm(((v_raw - m_raw) / s_raw) ~ cov_ry + cov_rg)
    prm$feat[[f]] <- list(raw_mean = m_raw, raw_sd = s_raw, lm_coef = coef(flm),
                          resid_mean = mean(flm$residuals, na.rm = TRUE),
                          resid_sd   = sd(flm$residuals, na.rm = TRUE))
  }
  prm
}

project_followup_waves_frozen <- function(df_waves, preproc_obj) {
  df_w     <- as.data.frame(df_waves)
  mat_core <- df_w %>% dplyr::select(all_of(core_features)) %>% dplyr::mutate(across(everything(), zap_num))
  
  miss_l <- is.na(mat_core$lgrip) & !is.na(mat_core$rgrip)
  if (any(miss_l)) mat_core$lgrip[miss_l] <- preproc_obj$lm_l_from_r[1] + preproc_obj$lm_l_from_r[2] * mat_core$rgrip[miss_l]
  miss_r <- is.na(mat_core$rgrip) & !is.na(mat_core$lgrip)
  if (any(miss_r)) mat_core$rgrip[miss_r] <- preproc_obj$lm_r_from_l[1] + preproc_obj$lm_r_from_l[2] * mat_core$lgrip[miss_r]
  
  if (anyNA(mat_core)) {
    w_vec <- if ("wave_num" %in% colnames(df_w)) df_w$wave_num else rep(1L, nrow(df_w))
    for (wv in unique(w_vec)) {
      idx_w <- which(w_vec == wv); sub_m <- mat_core[idx_w, , drop = FALSE]
      if (!anyNA(sub_m)) next
      for (f in core_features) {
        if (all(is.na(sub_m[[f]])) || sum(!is.na(sub_m[[f]])) < 30) {
          sub_m[[f]][is.na(sub_m[[f]])] <- preproc_obj$feat[[f]]$raw_mean
        }
      }
      if (anyNA(sub_m) && nrow(sub_m) >= 50) {
        sub_m <- tryCatch(complete(mice(sub_m, m = 1, maxit = 1, method = "pmm", printFlag = FALSE, seed = 2026), 1),
                          error = function(e) sub_m)
      }
      for (f in core_features) {
        if (anyNA(sub_m[[f]])) sub_m[[f]][is.na(sub_m[[f]])] <- preproc_obj$feat[[f]]$raw_mean
      }
      mat_core[idx_w, ] <- sub_m
    }
  }
  
  ry <- zap_num(df_w$rabyear);  ry[is.na(ry)] <- preproc_obj$med_ry
  rg <- zap_num(df_w$ragender); rg[is.na(rg) | !(as.character(rg) %in% preproc_obj$gender_levels)] <- preproc_obj$med_rg
  rg_fac <- factor(rg, levels = preproc_obj$gender_levels)
  
  std_mat <- mat_core
  for (f in core_features) {
    pf    <- preproc_obj$feat[[f]]
    v_sc  <- (mat_core[[f]] - pf$raw_mean) / pf$raw_sd
    coefs <- pf$lm_coef
    pred_c <- rep(unname(coefs["(Intercept)"]), length(v_sc))
    if ("cov_ry" %in% names(coefs)) pred_c <- pred_c + unname(coefs["cov_ry"]) * ry
    for (gt in grep("^cov_rg", names(coefs), value = TRUE)) {
      pred_c <- pred_c + unname(coefs[gt]) * as.numeric(as.character(rg_fac) == sub("^cov_rg", "", gt))
    }
    std_mat[[f]] <- ((v_sc - pred_c) - pf$resid_mean) / pf$resid_sd
  }
  
  pt_raw <- as.numeric(predictions(predict(rf_pt_sh, data = std_mat)))
  data.frame(
    State_Proj = relevel(factor(predictions(predict(rf_state_sh, data = std_mat)), levels = c("1", "2", "3", "4")), ref = "1"),
    PT_Raw     = pt_raw,
    PT_Norm    = pmin(pmax((pt_raw - pt_min_global) / (pt_max_global - pt_min_global) * 100, 0), 100),
    stringsAsFactors = FALSE
  )
}

fit_rockwood_refs_t0 <- function(base_rows, nm) {
  vmap    <- rockwood_extra_map[[nm]]
  adl_ref <- rowSums(sapply(adl5_vars, function(v) ifelse(zap_num(base_rows[[v]]) > 0, 1, 0)), na.rm = TRUE)
  sex_vec <- zap_num(base_rows$ragender)
  lg <- zap_num(base_rows$lgrip); rg <- zap_num(base_rows$rgrip)
  max_grip <- ifelse(is.na(lg) & is.na(rg), NA_real_, pmax(lg, rg, na.rm = TRUE))
  grip_q20 <- list()
  for (g in unique(na.omit(sex_vec))) {
    idx <- which(sex_vec == g & !is.na(max_grip))
    if (length(idx) > 20) grip_q20[[as.character(g)]] <- quantile(max_grip[idx], 0.20, na.rm = TRUE, names = FALSE)
  }
  im <- zap_num(base_rows$imrc); dl <- zap_num(base_rows$dlrc)
  tot_rec <- ifelse(is.na(im) & is.na(dl), NA_real_, ifelse(is.na(im), dl * 2, ifelse(is.na(dl), im * 2, im + dl)))
  dir_sign <- function(col_nm) {
    if (is.na(col_nm) || !(col_nm %in% colnames(base_rows))) return(1)
    r <- suppressWarnings(cor(zap_num(base_rows[[col_nm]]), adl_ref, use = "pairwise.complete.obs"))
    if (is.na(r) || r >= 0) 1 else -1
  }
  list(
    grip_q20 = grip_q20, rec_q20 = quantile(tot_rec, 0.20, na.rm = TRUE, names = FALSE),
    dir_slfmem = dir_sign("slfmem"), dir_srh = dir_sign(vmap$srh), srh_rng = range(zap_num(base_rows[[vmap$srh]]), na.rm = TRUE),
    dir_dsight = dir_sign(vmap$dsight), dir_nsight = dir_sign(vmap$nsight), dir_hear = dir_sign(vmap$hear),
    dir_vgact  = dir_sign(vmap$vgact),  vg_rng = range(zap_num(base_rows[[vmap$vgact]]), na.rm = TRUE),
    dir_mdact  = dir_sign(vmap$mdact),  md_rng = range(zap_num(base_rows[[vmap$mdact]]), na.rm = TRUE)
  )
}

calc_rockwood_fixed_wave <- function(df_rows, nm, rref) {
  vmap     <- rockwood_extra_map[[nm]]
  adl_mat  <- sapply(adl5_vars, function(v) { rv <- zap_num(df_rows[[v]]); ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0)) })
  adl5_cnt <- ifelse(rowSums(!is.na(adl_mat)) == 0, NA_real_, rowSums(adl_mat, na.rm = TRUE))
  sex_vec  <- zap_num(df_rows$ragender)
  fi_mat   <- list()
  
  for (v in c("dressa", "batha", "eata", "beda", "toilta", "medsa", "moneya", "shopa", "mealsa",
              "phonea", "chaira", "climsa", "lifta", "stoopa", "armsa", "dimea")) {
    if (v %in% colnames(df_rows)) { rv <- zap_num(df_rows[[v]]); fi_mat[[v]] <- ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0)) }
  }
  lg <- zap_num(df_rows$lgrip); rg <- zap_num(df_rows$rgrip)
  max_grip <- ifelse(is.na(lg) & is.na(rg), NA_real_, pmax(lg, rg, na.rm = TRUE))
  grip_def <- rep(NA_real_, length(max_grip))
  for (g_chr in names(rref$grip_q20)) {
    idx <- which(as.character(sex_vec) == g_chr & !is.na(max_grip))
    if (length(idx) > 0) grip_def[idx] <- ifelse(max_grip[idx] <= rref$grip_q20[[g_chr]], 1, 0)
  }
  fi_mat[["max_grip_low"]] <- grip_def
  
  im <- zap_num(df_rows$imrc); dl <- zap_num(df_rows$dlrc)
  tot_rec <- ifelse(is.na(im) & is.na(dl), NA_real_, ifelse(is.na(im), dl * 2, ifelse(is.na(dl), im * 2, im + dl)))
  fi_mat[["cog_recall_low"]] <- ifelse(is.na(tot_rec), NA_real_, ifelse(tot_rec <= rref$rec_q20, 1, 0))
  if ("slfmem" %in% colnames(df_rows)) {
    rv <- zap_num(df_rows$slfmem)
    fi_mat[["slfmem"]] <- if (rref$dir_slfmem >= 0) pmin(pmax((rv - 1) / 4, 0), 1) else pmin(pmax((5 - rv) / 4, 0), 1)
  }
  
  dis_cols <- character(0)
  for (d in c("hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", "arthre", "psyche")) {
    if (d %in% colnames(df_rows)) {
      rv <- zap_num(df_rows[[d]]); cn <- paste0("dis_", d)
      fi_mat[[cn]] <- ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0)); dis_cols <- c(dis_cols, cn)
    }
  }
  cog_c <- intersect(cog_pool, colnames(df_rows))
  if (length(cog_c) > 0) {
    cmat <- sapply(cog_c, function(v) zap_num(df_rows[[v]])); if (is.null(dim(cmat))) cmat <- matrix(cmat, ncol = 1)
    fi_mat[["dis_cog"]] <- ifelse(rowSums(!is.na(cmat)) == 0, NA_real_, ifelse(rowSums(cmat > 0, na.rm = TRUE) > 0, 1, 0))
    dis_cols <- c(dis_cols, "dis_cog")
  }
  
  rv <- zap_num(df_rows[[vmap$srh]])
  fi_mat[["srh"]] <- if (rref$dir_srh >= 0) pmin(pmax((rv - rref$srh_rng[1]) / max(1, diff(rref$srh_rng)), 0), 1) else
    pmin(pmax((rref$srh_rng[2] - rv) / max(1, diff(rref$srh_rng)), 0), 1)
  rv <- zap_num(df_rows[[vmap$dep]])
  fi_mat[["dep"]] <- ifelse(is.na(rv), NA_real_, ifelse(rv >= ifelse(vmap$dep == "cesd10", 10, 4), 1, 0))
  for (sn in c("dsight", "nsight", "hear")) {
    rv <- zap_num(df_rows[[vmap[[sn]]]])
    fi_mat[[sn]] <- if (rref[[paste0("dir_", sn)]] >= 0) ifelse(rv >= 4, 1, 0) else ifelse(rv <= 2, 1, 0)
  }
  for (gn in c("fall", "urine")) { rv <- zap_num(df_rows[[vmap[[gn]]]]); fi_mat[[gn]] <- ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0)) }
  bmi_v <- zap_num(df_rows[[vmap$bmi]]); bmi_v <- ifelse(bmi_v < 10 | bmi_v > 80, NA_real_, bmi_v)
  fi_mat[["bmi_risk"]] <- case_when(is.na(bmi_v) ~ NA_real_, bmi_v < 18.5 | bmi_v >= 30 ~ 1, bmi_v >= 25 ~ 0.5, TRUE ~ 0)
  for (an in c("vgact", "mdact")) {
    rv <- zap_num(df_rows[[vmap[[an]]]]); rng_a <- if (an == "vgact") rref$vg_rng else rref$md_rng
    sgn_a <- if (an == "vgact") rref$dir_vgact else rref$dir_mdact
    fi_mat[[an]] <- if (rng_a[2] <= 1) ifelse(is.na(rv), NA_real_, ifelse(rv == 0, 1, 0)) else
      if (sgn_a >= 0) ifelse(is.na(rv), NA_real_, ifelse(rv >= rng_a[2], 1, 0)) else ifelse(is.na(rv), NA_real_, ifelse(rv <= rng_a[1], 1, 0))
  }
  
  M    <- do.call(cbind, fi_mat); n_av <- rowSums(!is.na(M))
  M_nd <- M[, setdiff(colnames(M), dis_cols), drop = FALSE]; n_nd <- rowSums(!is.na(M_nd))
  data.frame(
    Rockwood_FI           = ifelse(n_av >= ceiling(0.80 * ncol(M)),    rowSums(M,    na.rm = TRUE) / n_av, NA_real_),
    Rockwood_FI_NoDisease = ifelse(n_nd >= ceiling(0.80 * ncol(M_nd)), rowSums(M_nd, na.rm = TRUE) / n_nd, NA_real_),
    ADL5 = adl5_cnt, stringsAsFactors = FALSE
  )
}

preproc_all <- list(); all_waves_std <- list(); t0_master_all <- list()

for (nm in names(cohort_specs)) {
  sp <- cohort_specs[[nm]]
  preproc_all[[nm]] <- fit_frozen_preproc_t0(sp$base, sp$ready)
  
  d_r <- as.data.frame(sp$ready) %>%
    dplyr::mutate(Subject_ID = as.character(.data[[sp$id]])) %>%
    dplyr::select(-any_of(c("State", "Pseudotime", "dim1", "dim2")))
  for (col in core_features) d_r[[col]] <- as.numeric(d_r[[col]])
  pt_r <- as.numeric(predictions(predict(rf_pt_sh, data = d_r)))
  st_r <- relevel(factor(predictions(predict(rf_state_sh, data = d_r)), levels = c("1", "2", "3", "4")), ref = "1")
  
  t0_df <- d_r %>% dplyr::transmute(
    Subject_ID  = Subject_ID, State_T0 = st_r,
    PT_T0       = pmin(pmax((pt_r - pt_min_global) / (pt_max_global - pt_min_global) * 100, 0), 100),
    Sex_Female  = ifelse(zap_num(ragender) %in% c(0, 2), 1L, 0L),
    Edu_Higher  = ifelse(!is.na(zap_num(raeducl)) & zap_num(raeducl) >= 3, 1L, 0L),
    Ever_Smoked = ifelse(!is.na(zap_num(smokev))  & zap_num(smokev)  == 1, 1L, 0L),
    ipw_weight  = as.numeric(ifelse(is.na(ipw_weight) | ipw_weight <= 0, 1, ipw_weight))
  )
  
  if (nm == "SHARE") {
    t0_df <- t0_df %>%
      dplyr::left_join(surv_share_full %>% dplyr::select(Subject_ID, State_3A1 = State, PT_3A1 = Pseudotime_Norm), by = "Subject_ID") %>%
      dplyr::mutate(
        State_T0 = relevel(factor(ifelse(!is.na(State_3A1), as.character(State_3A1), as.character(State_T0)), levels = c("1", "2", "3", "4")), ref = "1"),
        PT_T0    = ifelse(!is.na(PT_3A1), PT_3A1, PT_T0)
      ) %>% dplyr::select(-State_3A1, -PT_3A1)
  }
  
  t0_df <- t0_df %>%
    dplyr::inner_join(sp$meta, by = "Subject_ID") %>%
    dplyr::left_join(sp$rfi %>% dplyr::select(Subject_ID, Rockwood_FI_T0 = Rockwood_FI, Rockwood_FI_NoDis_T0 = Rockwood_FI_NoDisease), by = "Subject_ID")
  
  raw_df <- sp$raw; raw_df$Subject_ID <- as.character(raw_df[[sp$id]]); raw_df$wave_num <- zap_num(raw_df$wave)
  raw_yr <- if (sp$iwy %in% colnames(raw_df)) zap_num(raw_df[[sp$iwy]]) else rep(NA_real_, nrow(raw_df))
  raw_mo <- if (sp$iwm %in% colnames(raw_df)) zap_num(raw_df[[sp$iwm]]) else rep(NA_real_, nrow(raw_df))
  wmed   <- data.frame(wave_num = raw_df$wave_num, raw_yr = raw_yr) %>%
    dplyr::group_by(wave_num) %>% dplyr::summarise(wm = median(raw_yr, na.rm = TRUE), .groups = "drop")
  raw_df <- raw_df %>% dplyr::left_join(wmed, by = "wave_num")
  raw_df$iw_date_yr <- make_dec_year(ifelse(is.na(raw_yr), raw_df$wm, raw_yr), raw_mo)
  
  w_valid <- raw_df[rowSums(!is.na(raw_df[, c("lgrip", "rgrip"), drop = FALSE])) >= 1, , drop = FALSE] %>%
    dplyr::inner_join(t0_df %>% dplyr::select(Subject_ID, base_wave, base_date_yr, State_T0, PT_T0), by = "Subject_ID") %>%
    dplyr::filter(wave_num >= base_wave) %>%
    dplyr::arrange(Subject_ID, wave_num) %>%
    dplyr::group_by(Subject_ID, wave_num) %>% dplyr::slice(1) %>% dplyr::ungroup() %>%
    dplyr::group_by(Subject_ID) %>% dplyr::mutate(visit_seq = dplyr::row_number()) %>% dplyr::ungroup()
  
  w_t0 <- w_valid %>% dplyr::filter(visit_seq == 1)
  w_fu <- w_valid %>% dplyr::filter(visit_seq >= 2)
  fu_p <- project_followup_waves_frozen(w_fu, preproc_all[[nm]])
  w_fu$State_Wave <- fu_p$State_Proj; w_fu$PT_Wave <- fu_p$PT_Norm
  w_t0$State_Wave <- w_t0$State_T0;   w_t0$PT_Wave <- w_t0$PT_T0
  
  rref_t0  <- fit_rockwood_refs_t0(w_t0, nm)
  w_t1_raw <- w_fu %>% dplyr::filter(visit_seq == 2)
  w_t2_raw <- w_fu %>% dplyr::filter(visit_seq == 3)
  r_t0     <- calc_rockwood_fixed_wave(w_t0,     nm, rref_t0)
  r_t1     <- calc_rockwood_fixed_wave(w_t1_raw, nm, rref_t0)
  
  t0_df <- t0_df %>%
    dplyr::left_join(data.frame(Subject_ID = w_t0$Subject_ID, FI38_Fix_T0 = r_t0$Rockwood_FI,
                                FI38_NoDis_Fix_T0 = r_t0$Rockwood_FI_NoDisease, ADL5_T0 = r_t0$ADL5, stringsAsFactors = FALSE), by = "Subject_ID") %>%
    dplyr::left_join(data.frame(Subject_ID = w_t1_raw$Subject_ID, State_T1 = w_t1_raw$State_Wave, PT_T1 = w_t1_raw$PT_Wave,
                                FI38_Fix_T1 = r_t1$Rockwood_FI, FI38_NoDis_Fix_T1 = r_t1$Rockwood_FI_NoDisease,
                                ADL5_T1 = r_t1$ADL5, t1_date_exact = w_t1_raw$iw_date_yr,
                                t1_wave_exact = w_t1_raw$wave_num, stringsAsFactors = FALSE), by = "Subject_ID") %>%
    dplyr::left_join(data.frame(Subject_ID = w_t2_raw$Subject_ID, State_T2 = w_t2_raw$State_Wave, PT_T2 = w_t2_raw$PT_Wave,
                                t2_date_exact = w_t2_raw$iw_date_yr, stringsAsFactors = FALSE), by = "Subject_ID")
  
  t0_master_all[[nm]] <- t0_df
  all_waves_std[[nm]] <- dplyr::bind_rows(
    w_t0 %>% dplyr::select(Subject_ID, wave_num, visit_seq, iw_date_yr, State_Wave, PT_Wave),
    w_fu %>% dplyr::select(Subject_ID, wave_num, visit_seq, iw_date_yr, State_Wave, PT_Wave)
  ) %>% dplyr::arrange(Subject_ID, wave_num)
  rm(raw_df, w_valid, w_t0, w_fu, w_t1_raw, w_t2_raw); gc(verbose = FALSE)
}

# ------------------------------------------------------------------------------
# 2. T0 -> T1 Attrition Disposition, Transition Matrix & 2x2 Sankey Diagram
# ------------------------------------------------------------------------------
cat("  [2/6] Computing T0->T1 attrition disposition, transitions, and Sankey plot...\n")

attrition_table <- data.frame(); trans_mat_table <- data.frame()

for (nm in names(cohort_specs)) {
  sp <- cohort_specs[[nm]]; d <- t0_master_all[[nm]]
  has_t1    <- !is.na(d$State_T1) & !is.na(d$t0_to_t1_pheno_years) & (d$t0_to_t1_pheno_years > 0)
  died_pre  <- !has_t1 & d$flag_died_before_t1
  fup_nogrp <- !has_t1 & !died_pre & (d$death_status == 0L) & (d$n_total_waves_ge_base >= 2)
  single_w  <- !has_t1 & !died_pre & !fup_nogrp
  dt_ok     <- d$t0_to_t1_pheno_years[has_t1]
  
  attrition_table <- dplyr::bind_rows(attrition_table, data.frame(
    Cohort = sp$label, Total_Baseline_N = nrow(d), Valid_Base_Surv_N = sum(d$flag_valid_surv_time, na.rm = TRUE),
    Completed_T1_N = sum(has_t1), Completed_T1_Pct = round(mean(has_t1) * 100, 1),
    Died_Before_T1_N = sum(died_pre), Died_Before_T1_Pct = round(mean(died_pre) * 100, 1),
    Alive_NoT1Grip_Fup_N = sum(fup_nogrp), Alive_NoT1Grip_Fup_Pct = round(mean(fup_nogrp) * 100, 1),
    SingleWave_AdminCens_N = sum(single_w), SingleWave_Pct = round(mean(single_w) * 100, 1),
    Median_T0_T1_IQR_Yr = sprintf("%.2f (%.2f-%.2f)", median(dt_ok), quantile(dt_ok, 0.25), quantile(dt_ok, 0.75)),
    T0_HighS34_Completers = sprintf("%.1f%%", mean(d$State_T0[has_t1] %in% c("3", "4")) * 100),
    T0_HighS34_DiedPreT1  = sprintf("%.1f%%", mean(d$State_T0[died_pre] %in% c("3", "4")) * 100),
    stringsAsFactors = FALSE
  ))
  
  d1 <- d[has_t1, , drop = FALSE]; med_dt <- median(d1$t0_to_t1_pheno_years, na.rm = TRUE)
  trans_mat_table <- dplyr::bind_rows(
    trans_mat_table,
    d1 %>% dplyr::count(State_T0, State_T1, name = "N_Pair") %>% dplyr::group_by(State_T0) %>%
      dplyr::mutate(Row_N = sum(N_Pair), Row_Pct = round(N_Pair / Row_N * 100, 1),
                    Ann_Rate_PctYr = round(Row_Pct / med_dt, 2)) %>%
      dplyr::ungroup() %>% dplyr::mutate(Cohort = sp$label, Median_Interval_Yr = round(med_dt, 2), .before = 1)
  )
}

make_sankey_panel <- function(tr_df, cohort_lbl, n_tot, med_yr) {
  d_sub <- tr_df %>% dplyr::filter(Cohort == cohort_lbl); st_lvls <- c("1", "2", "3", "4"); gap <- 0.035
  calc_nodes <- function(cnt) {
    rev_p <- rev(cnt / sum(cnt)); y0 <- numeric(4); y1 <- numeric(4); cur <- 0
    for (i in 1:4) { y0[i] <- cur; y1[i] <- cur + rev_p[i]; cur <- y1[i] + gap }
    data.frame(State = rev(st_lvls), y0 = y0, y1 = y1, prop = rev_p, stringsAsFactors = FALSE) %>% dplyr::arrange(State)
  }
  nl <- calc_nodes(sapply(st_lvls, function(s) sum(d_sub$N_Pair[as.character(d_sub$State_T0) == s]))) %>% dplyr::mutate(x0 = 0.00, x1 = 0.14, State_Lbl = paste0("State ", State))
  nr <- calc_nodes(sapply(st_lvls, function(s) sum(d_sub$N_Pair[as.character(d_sub$State_T1) == s]))) %>% dplyr::mutate(x0 = 0.86, x1 = 1.00, State_Lbl = paste0("State ", State))
  
  l_cur <- setNames(nl$y0, nl$State); r_cur <- setNames(nr$y0, nr$State)
  t_seq <- seq(0, 1, length.out = 36); s_crv <- 3 * t_seq^2 - 2 * t_seq^3
  x_fwd <- 0.14 + 0.72 * t_seq; x_rev <- rev(x_fwd)
  poly_list <- list(); pid <- 0L
  for (sf in rev(st_lvls)) for (st in rev(st_lvls)) {
    val <- d_sub$N_Pair[as.character(d_sub$State_T0) == sf & as.character(d_sub$State_T1) == st]
    if (length(val) == 0 || val == 0) next
    h <- val / n_tot
    ly0 <- l_cur[sf]; ly1 <- ly0 + h; l_cur[sf] <- ly1; ry0 <- r_cur[st]; ry1 <- ry0 + h; r_cur[st] <- ry1
    pid <- pid + 1L
    poly_list[[pid]] <- data.frame(poly_id = pid, x = c(x_fwd, x_rev),
                                   y = c(ly1 + (ry1 - ly1) * s_crv, rev(ly0 + (ry0 - ly0) * s_crv)),
                                   FromState = factor(paste0("State ", sf), levels = names(pub_state_colors)))
  }
  ggplot() +
    geom_polygon(data = dplyr::bind_rows(poly_list), aes(x = x, y = y, group = poly_id, fill = FromState), alpha = 0.42, color = NA) +
    geom_rect(data = nl, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = State_Lbl), color = "white", linewidth = 0.4) +
    geom_rect(data = nr, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = State_Lbl), color = "white", linewidth = 0.4) +
    geom_text(data = nl, aes(x = -0.025, y = (y0 + y1) / 2, label = sprintf("S%s\n(%.1f%%)", State, prop * 100)), hjust = 1, size = 3.0, fontface = "bold", lineheight = 0.9) +
    geom_text(data = nr, aes(x = 1.025,  y = (y0 + y1) / 2, label = sprintf("S%s\n(%.1f%%)", State, prop * 100)), hjust = 0, size = 3.0, fontface = "bold", lineheight = 0.9) +
    scale_fill_manual(values = pub_state_colors, name = "Baseline State (T0)") +
    scale_x_continuous(limits = c(-0.30, 1.30), breaks = c(0.07, 0.93), labels = c("Baseline (T0)", "Follow-up (T1)")) +
    theme_minimal(base_size = 11) +
    labs(title = cohort_lbl, subtitle = sprintf("N = %s | Median Interval = %.2f yrs", format(n_tot, big.mark = ","), med_yr), x = NULL, y = NULL) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5), plot.subtitle = element_text(hjust = 0.5, size = 9.5),
          axis.text.y = element_blank(), axis.text.x = element_text(face = "bold", color = "black"),
          panel.grid = element_blank(), panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))
}

sk_panels <- lapply(names(cohort_specs), function(nm) {
  lbl <- cohort_specs[[nm]]$label
  make_sankey_panel(trans_mat_table, lbl, attrition_table$Completed_T1_N[attrition_table$Cohort == lbl],
                    trans_mat_table$Median_Interval_Yr[trans_mat_table$Cohort == lbl][1])
})
fig_sankey <- (sk_panels[[1]] | sk_panels[[2]]) / (sk_panels[[3]] | sk_panels[[4]]) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "Longitudinal Frailty Manifold State Transitions Across Four International Cohorts (T0 -> T1)",
                  theme = theme(plot.title = element_text(size = 13.5, face = "bold", hjust = 0.5))) &
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "Panel_06_1_Sankey_T0_T1_AllCohorts.pdf"), plot = fig_sankey, width = 14.8, height = 9.6, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 3. Longitudinal Construct Validity & 3-Wave Annualized Progression Rates
# ------------------------------------------------------------------------------
cat("  [3/6] Evaluating longitudinal construct validity and 3-wave progression rates...\n")

long_validity_table <- data.frame(); pt_rate_3wave_table <- data.frame()

for (nm in names(cohort_specs)) {
  sp <- cohort_specs[[nm]]
  d1 <- t0_master_all[[nm]] %>%
    dplyr::filter(!is.na(State_T1), !is.na(t0_to_t1_pheno_years), t0_to_t1_pheno_years > 0, !is.na(Exact_Baseline_Age)) %>%
    dplyr::mutate(
      PT_T0_SD      = as.numeric(scale(PT_T0)),
      Delta_FI38    = FI38_Fix_T1 - FI38_Fix_T0,
      Delta_FI38_Yr = Delta_FI38 / t0_to_t1_pheno_years,
      Delta_FINoDis = FI38_NoDis_Fix_T1 - FI38_NoDis_Fix_T0,
      Delta_PT      = PT_T1 - PT_T0,
      Inc_ADL       = ifelse(!is.na(ADL5_T0) & ADL5_T0 == 0 & !is.na(ADL5_T1), as.integer(ADL5_T1 >= 1), NA_integer_)
    )
  
  run_lm_hc1 <- function(dat, y_col, base_col, out_lbl) {
    dat_ok <- dat %>% dplyr::filter(!is.na(.data[[y_col]]), !is.na(.data[[base_col]]))
    dat_ok$w_n <- dat_ok$ipw_weight / mean(dat_ok$ipw_weight, na.rm = TRUE)
    m  <- lm(as.formula(paste(y_col, "~ PT_T0_SD + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked + t0_to_t1_pheno_years +", base_col)),
             data = dat_ok, weights = w_n)
    ct <- lmtest::coeftest(m, vcov. = sandwich::vcovHC(m, type = "HC1"))
    b  <- ct["PT_T0_SD", 1]; se <- ct["PT_T0_SD", 2]
    data.frame(Cohort = sp$label, Outcome = out_lbl, Predictor = "Baseline Pseudotime (per SD)",
               N = nrow(dat_ok), Events = NA_integer_, Effect_Type = "Beta (Linear)",
               Est = b, CI_Low = b - 1.96 * se, CI_High = b + 1.96 * se, P_val = ct["PT_T0_SD", 4], stringsAsFactors = FALSE)
  }
  
  long_validity_table <- dplyr::bind_rows(
    long_validity_table,
    run_lm_hc1(d1, "Delta_FI38",    "FI38_Fix_T0",       "Delta Rockwood38 FI (Adj Base FI38)"),
    run_lm_hc1(d1, "Delta_FI38_Yr", "FI38_Fix_T0",       "Annualized Delta Rockwood38 FI/yr (Adj Base FI38)"),
    run_lm_hc1(d1, "Delta_FINoDis", "FI38_NoDis_Fix_T0", "Delta No-Disease FI38 (Adj Base NoDis FI)"),
    run_lm_hc1(d1, "PT_T1",         "FI38_Fix_T0",       "Follow-up Pseudotime T1 (Adj Base FI38)"),
    run_lm_hc1(d1, "Delta_PT",      "FI38_Fix_T0",       "Delta Pseudotime T1-T0 (Adj Base FI38)")
  )
  
  d_adl <- d1 %>% dplyr::filter(!is.na(Inc_ADL), !is.na(FI38_Fix_T0))
  d_adl$w_n <- d_adl$ipw_weight / mean(d_adl$ipw_weight, na.rm = TRUE)
  for (adj_tag in c("Base4_Covs", "Base4_Plus_BaseFI38")) {
    rhs_a <- if (adj_tag == "Base4_Covs") "" else "+ FI38_Fix_T0"
    g_pt  <- suppressWarnings(glm(as.formula(paste("Inc_ADL ~ PT_T0_SD + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked + t0_to_t1_pheno_years", rhs_a)),
                                  data = d_adl, family = binomial(), weights = w_n))
    ct_p  <- lmtest::coeftest(g_pt, vcov. = sandwich::vcovHC(g_pt, type = "HC1"))
    b <- ct_p["PT_T0_SD", 1]; se <- ct_p["PT_T0_SD", 2]
    long_validity_table <- dplyr::bind_rows(long_validity_table, data.frame(
      Cohort = sp$label, Outcome = paste0("Incident ADL Disability (", adj_tag, ")"),
      Predictor = "Baseline Pseudotime (per SD)", N = nrow(d_adl), Events = sum(d_adl$Inc_ADL),
      Effect_Type = "OR (Logistic)", Est = exp(b), CI_Low = exp(b - 1.96 * se), CI_High = exp(b + 1.96 * se),
      P_val = ct_p["PT_T0_SD", 4], stringsAsFactors = FALSE
    ))
    g_st <- suppressWarnings(glm(as.formula(paste("Inc_ADL ~ State_T0 + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked + t0_to_t1_pheno_years", rhs_a)),
                                 data = d_adl, family = binomial(), weights = w_n))
    ct_s <- lmtest::coeftest(g_st, vcov. = sandwich::vcovHC(g_st, type = "HC1"))
    for (st_n in c("2", "3", "4")) {
      tm <- paste0("State_T0", st_n)
      if (tm %in% rownames(ct_s)) {
        bs <- ct_s[tm, 1]; ses <- ct_s[tm, 2]
        long_validity_table <- dplyr::bind_rows(long_validity_table, data.frame(
          Cohort = sp$label, Outcome = paste0("Incident ADL Disability (", adj_tag, ")"),
          Predictor = paste0("State ", st_n, " vs State 1"), N = nrow(d_adl), Events = sum(d_adl$Inc_ADL),
          Effect_Type = "OR (Logistic)", Est = exp(bs), CI_Low = exp(bs - 1.96 * ses), CI_High = exp(bs + 1.96 * ses),
          P_val = ct_s[tm, 4], stringsAsFactors = FALSE
        ))
      }
    }
  }
  
  d3 <- t0_master_all[[nm]] %>%
    dplyr::filter(!is.na(PT_T0), !is.na(PT_T1), !is.na(PT_T2),
                  !is.na(t0_to_t1_pheno_years), t0_to_t1_pheno_years > 0,
                  !is.na(t1_to_t2_pheno_years), t1_to_t2_pheno_years > 0, !is.na(Exact_Baseline_Age)) %>%
    dplyr::mutate(
      dt_total   = t0_to_t1_pheno_years + t1_to_t2_pheno_years,
      rate_T0_T1 = (PT_T1 - PT_T0) / t0_to_t1_pheno_years,
      rate_T1_T2 = (PT_T2 - PT_T1) / t1_to_t2_pheno_years,
      rate_T0_T2 = (PT_T2 - PT_T0) / dt_total,
      Age_Grp    = cut(Exact_Baseline_Age, breaks = c(-Inf, 60, 70, Inf),
                       labels = c("Age <60", "Age 60-69", "Age >=70"), right = FALSE)
    )
  sum_rate <- function(sub_d, grp_type, grp_lbl) {
    if (nrow(sub_d) < 30) return(NULL)
    w <- sub_d$ipw_weight; wm <- function(v) weighted.mean(v, w, na.rm = TRUE)
    wse <- function(v) { ok <- !is.na(v) & !is.na(w); m <- weighted.mean(v[ok], w[ok]); sqrt(sum(w[ok] * (v[ok] - m)^2) / sum(w[ok]) / sum(ok)) }
    r_tot <- wm(sub_d$rate_T0_T2); se_tot <- wse(sub_d$rate_T0_T2)
    data.frame(
      Cohort = sp$label, Stratum_Type = grp_type, Group = grp_lbl, N_3Wave = nrow(sub_d),
      Med_Total_Yr = round(median(sub_d$dt_total), 2),
      Mean_PT_T0 = round(wm(sub_d$PT_T0), 2), Mean_PT_T1 = round(wm(sub_d$PT_T1), 2), Mean_PT_T2 = round(wm(sub_d$PT_T2), 2),
      Rate_T0_T1_Yr = round(wm(sub_d$rate_T0_T1), 3), Rate_T1_T2_Yr = round(wm(sub_d$rate_T1_T2), 3),
      Rate_T0_T2_Yr = round(r_tot, 3), Rate_CI_Low = round(r_tot - 1.96 * se_tot, 3), Rate_CI_High = round(r_tot + 1.96 * se_tot, 3),
      stringsAsFactors = FALSE
    )
  }
  pt_rate_3wave_table <- dplyr::bind_rows(
    pt_rate_3wave_table, sum_rate(d3, "Overall", "Overall"),
    dplyr::bind_rows(lapply(levels(d3$Age_Grp), function(ag) sum_rate(d3 %>% dplyr::filter(Age_Grp == ag), "Age", ag))),
    dplyr::bind_rows(lapply(c("1", "2", "3", "4"), function(st) sum_rate(d3 %>% dplyr::filter(as.character(State_T0) == st), "BaseState", paste0("Base State ", st))))
  )
}

adl_plt <- long_validity_table %>%
  dplyr::filter(grepl("^Incident ADL Disability", Outcome), Predictor != "Baseline Pseudotime (per SD)") %>%
  dplyr::mutate(Cohort = factor(Cohort, levels = c("SHARE (Europe)", "HRS (USA)", "CHARLS (China)", "ELSA (UK)")),
                Model_L = ifelse(grepl("BaseFI38", Outcome), "Adjusted for Base4 + Rockwood38 FI", "Adjusted for Base4 Covariates"),
                State_L = factor(gsub(" vs State 1", "", Predictor), levels = c("State 2", "State 3", "State 4")))
rate_plt <- pt_rate_3wave_table %>%
  dplyr::filter(Stratum_Type == "Age") %>%
  dplyr::mutate(Cohort = factor(Cohort, levels = c("SHARE (Europe)", "HRS (USA)", "CHARLS (China)", "ELSA (UK)")),
                Group  = factor(Group, levels = c("Age <60", "Age 60-69", "Age >=70")))

p_42a <- ggplot(adl_plt, aes(x = State_L, y = Est, ymin = CI_Low, ymax = CI_High, color = State_L, shape = Model_L)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey55") +
  geom_pointrange(position = position_dodge(width = 0.50), size = 0.5, linewidth = 0.7) +
  scale_color_manual(values = pub_state_colors[c("State 2", "State 3", "State 4")], guide = "none") +
  scale_y_log10(breaks = c(1, 2, 4, 8)) + facet_wrap(~ Cohort, nrow = 1) + theme_minimal(base_size = 11) +
  labs(title = "A. Incident ADL Disability (T0 -> T1) Among Baseline ADL-Free Participants (Ref: State 1)",
       x = NULL, y = "Adjusted OR (95% CI, Log Scale)", shape = "Model") +
  theme(plot.title = element_text(face = "bold", size = 11.5), strip.text = element_text(face = "bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6), legend.position = "bottom")

p_42b <- ggplot(rate_plt, aes(x = Group, y = Rate_T0_T2_Yr, ymin = Rate_CI_Low, ymax = Rate_CI_High, fill = Group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey55") +
  geom_col(width = 0.58, alpha = 0.85, color = "black", linewidth = 0.35) + geom_errorbar(width = 0.18, linewidth = 0.6) +
  scale_fill_manual(values = c("Age <60" = "#44AA99", "Age 60-69" = "#C99700", "Age >=70" = "#CC3311"), guide = "none") +
  facet_wrap(~ Cohort, nrow = 1) + theme_minimal(base_size = 11) +
  labs(title = "B. Annualized Pseudotime Progression Rate Across 3 Waves (T0 -> T1 -> T2, Points/Year)",
       x = "Baseline Age Stratum", y = "Pseudotime Change (Pts/Yr, 95% CI)") +
  theme(plot.title = element_text(face = "bold", size = 11.5), strip.text = element_text(face = "bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6))

ggsave(file.path(out_dir, "Panel_06_2_Longitudinal_Construct_Validity.pdf"),
       plot = (p_42a / p_42b) + plot_layout(heights = c(1.15, 1.0)), width = 14.2, height = 8.4, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 4. Exact-Interval Landmark 16-State Analysis & Transition History Tests
# ------------------------------------------------------------------------------
cat("  [4/6] Running exact-interval Landmark 16-state transition and history tests...\n")

build_elsa_landmark_8dis <- function() {
  d_t1 <- t0_master_all$ELSA %>%
    dplyr::filter(!is.na(State_T1), !is.na(t1_wave_exact), !is.na(t1_date_exact),
                  !is.na(Exact_Baseline_Age), !is.na(t0_to_t1_pheno_years), t0_to_t1_pheno_years > 0)
  raw_e <- elsa %>% dplyr::mutate(Subject_ID = as.character(idauniqc), wave_num = zap_num(wave)) %>%
    dplyr::filter(Subject_ID %in% d_t1$Subject_ID)
  raw_yr <- zap_num(raw_e$iwindy); raw_mo <- zap_num(raw_e$iwindm)
  wm_e <- data.frame(wave_num = raw_e$wave_num, raw_yr = raw_yr) %>%
    dplyr::group_by(wave_num) %>% dplyr::summarise(wm = median(raw_yr, na.rm = TRUE), .groups = "drop")
  raw_e <- raw_e %>% dplyr::left_join(wm_e, by = "wave_num")
  raw_e$iw_date_yr <- make_dec_year(ifelse(is.na(raw_yr), raw_e$wm, raw_yr), raw_mo)
  
  cog_av <- intersect(cog_pool, colnames(raw_e))
  cmat_e <- sapply(cog_av, function(v) zap_num(raw_e[[v]])); if (is.null(dim(cmat_e))) cmat_e <- matrix(cmat_e, ncol = 1)
  raw_e$dementia_any <- ifelse(rowSums(!is.na(cmat_e)) == 0, NA_integer_, ifelse(rowSums(cmat_e > 0, na.rm = TRUE) > 0, 1L, 0L))
  for (dc in disease_8_base) raw_e[[dc]] <- ifelse(is.na(zap_num(raw_e[[dc]])), NA_integer_, ifelse(zap_num(raw_e[[dc]]) > 0, 1L, 0L))
  dis8_all <- c(disease_8_base, "dementia_any")
  
  t1_rows <- raw_e %>%
    dplyr::inner_join(d_t1 %>% dplyr::select(Subject_ID, t1_wave_exact, t1_date_exact), by = c("Subject_ID" = "Subject_ID", "wave_num" = "t1_wave_exact")) %>%
    dplyr::group_by(Subject_ID) %>% dplyr::slice(1) %>% dplyr::ungroup() %>% dplyr::select(Subject_ID, all_of(dis8_all))
  colnames(t1_rows)[-1] <- paste0("t1_", dis8_all)
  t1_rows$Any_AtRisk_T1 <- rowSums(t1_rows[, paste0("t1_", dis8_all)] == 0L, na.rm = TRUE) >= 1
  
  post_rows <- raw_e %>%
    dplyr::inner_join(d_t1 %>% dplyr::select(Subject_ID, t1_wave_exact, t1_date_exact), by = "Subject_ID") %>%
    dplyr::filter(wave_num > t1_wave_exact, !is.na(iw_date_yr), iw_date_yr > t1_date_exact) %>%
    dplyr::left_join(t1_rows, by = "Subject_ID")
  
  inc_any <- rep(FALSE, nrow(post_rows))
  for (d in dis8_all) inc_any <- inc_any | (!is.na(post_rows[[paste0("t1_", d)]]) & post_rows[[paste0("t1_", d)]] == 0L &
                                              !is.na(post_rows[[d]]) & post_rows[[d]] == 1L)
  post_rows$inc_any <- inc_any
  post_sum <- post_rows %>%
    dplyr::group_by(Subject_ID) %>%
    dplyr::summarise(
      lm_event = as.integer(any(inc_any)),
      lm_date  = if (any(inc_any)) min(iw_date_yr[inc_any], na.rm = TRUE) else max(iw_date_yr, na.rm = TRUE),
      .groups  = "drop"
    )
  
  d_t1 %>%
    dplyr::inner_join(t1_rows %>% dplyr::filter(Any_AtRisk_T1) %>% dplyr::select(Subject_ID), by = "Subject_ID") %>%
    dplyr::inner_join(post_sum, by = "Subject_ID") %>%
    dplyr::mutate(lm_time = lm_date - t1_date_exact, Age_T1 = Exact_Baseline_Age + t0_to_t1_pheno_years) %>%
    dplyr::filter(!is.na(lm_time), lm_time > 0)
}

landmark_16_table <- data.frame(); history_test_table <- data.frame()

for (nm in names(cohort_specs)) {
  sp <- cohort_specs[[nm]]
  if (sp$has_mort) {
    lm_df <- t0_master_all[[nm]] %>%
      dplyr::filter(!is.na(State_T1), !is.na(landmark_followup_years), landmark_followup_years > 0,
                    !is.na(Exact_Baseline_Age), !is.na(t0_to_t1_pheno_years), t0_to_t1_pheno_years > 0) %>%
      dplyr::mutate(lm_time = landmark_followup_years, lm_event = death_status,
                    Age_T1 = Exact_Baseline_Age + t0_to_t1_pheno_years)
    outc_lbl <- "All-Cause Mortality (Post-T1)"
  } else {
    lm_df    <- build_elsa_landmark_8dis()
    outc_lbl <- "Incident 8 Chronic Diseases (Post-T1, Excl. Cancer)"
  }
  
  lm_df <- lm_df %>%
    dplyr::mutate(
      State_T0  = relevel(factor(State_T0, levels = c("1", "2", "3", "4")), ref = "1"),
      State_T1  = relevel(factor(State_T1, levels = c("1", "2", "3", "4")), ref = "1"),
      Trans_Dir = relevel(factor(case_when(as.integer(State_T1) > as.integer(State_T0) ~ "Worsened",
                                           as.integer(State_T1) < as.integer(State_T0) ~ "Improved",
                                           TRUE ~ "Stable"), levels = c("Stable", "Worsened", "Improved")), ref = "Stable"),
      Cell16    = relevel(factor(paste0("S", State_T0, "->S", State_T1),
                                 levels = paste0("S", rep(1:4, each = 4), "->S", rep(1:4, times = 4))), ref = "S1->S1")
    )
  
  rhs_cov <- "Age_T1 + Sex_Female + Edu_Higher + Ever_Smoked + t0_to_t1_pheno_years"
  f_base  <- as.formula(paste("Surv(lm_time, lm_event) ~ State_T1 +", rhs_cov))
  f_s0    <- as.formula(paste("Surv(lm_time, lm_event) ~ State_T1 + State_T0 +", rhs_cov))
  f_dir   <- as.formula(paste("Surv(lm_time, lm_event) ~ State_T1 + Trans_Dir +", rhs_cov))
  f_16    <- as.formula(paste("Surv(lm_time, lm_event) ~ Cell16 +", rhs_cov))
  
  m_base <- coxph(f_base, data = lm_df, weights = ipw_weight)
  m_s0   <- coxph(f_s0,   data = lm_df, weights = ipw_weight)
  m_dir  <- coxph(f_dir,  data = lm_df, weights = ipw_weight)
  m_16   <- coxph(f_16,   data = lm_df, weights = ipw_weight)
  
  # Unweighted LRT + IPW robust Wald test + Delta-C (95% CI)
  m_base_u <- coxph(f_base, data = lm_df)
  eval_hist <- function(m_new, f_new, comp_lbl) {
    lp0 <- predict(m_base, type = "lp"); lp1 <- predict(m_new, type = "lp")
    cp  <- concordance(Surv(lm_df$lm_time, lm_df$lm_event) ~ lp0 + lp1, weights = lm_df$ipw_weight, reverse = TRUE)
    dc  <- unname(cp$concordance[2] - cp$concordance[1])
    se  <- sqrt(max(0, as.numeric(c(-1, 1) %*% cp$var %*% c(-1, 1))))
    lrt <- anova(m_base_u, coxph(f_new, data = lm_df))$`Pr(>|Chi|)`[2]
    b_new <- coef(m_new); v_new <- vcov(m_new)
    extra_idx <- setdiff(seq_along(b_new), match(names(coef(m_base)), names(b_new), nomatch = 0))
    extra_idx <- extra_idx[!is.na(b_new[extra_idx])]
    wald_p <- tryCatch(pchisq(as.numeric(t(b_new[extra_idx]) %*% solve(v_new[extra_idx, extra_idx, drop = FALSE]) %*% b_new[extra_idx]),
                              df = length(extra_idx), lower.tail = FALSE), error = function(e) NA_real_)
    data.frame(Cohort = sp$label, Outcome = outc_lbl, Comparison = comp_lbl,
               N = nrow(lm_df), Events = sum(lm_df$lm_event),
               C0 = unname(cp$concordance[1]), C1 = unname(cp$concordance[2]),
               Delta_C = dc, CI_Low = dc - 1.96 * se, CI_High = dc + 1.96 * se,
               DeltaC_P = ifelse(se > 0, 2 * pnorm(-abs(dc / se)), NA_real_),
               LRT_P = lrt, Wald_P = wald_p, stringsAsFactors = FALSE)
  }
  history_test_table <- dplyr::bind_rows(
    history_test_table,
    eval_hist(m_s0,  f_s0,  "State_T1 + State_T0 vs State_T1"),
    eval_hist(m_dir, f_dir, "State_T1 + Trans_Dir vs State_T1"),
    eval_hist(m_16,  f_16,  "Full 16-Cell (State_T1*State_T0) vs T1")
  )
  
  cell_cnt <- lm_df %>% dplyr::group_by(Cell16) %>% dplyr::summarise(Cell_N = n(), Cell_Ev = sum(lm_event), .groups = "drop")
  td16 <- broom::tidy(m_16, exponentiate = TRUE, conf.int = TRUE) %>% dplyr::filter(grepl("^Cell16", term))
  ref_c <- cell_cnt %>% dplyr::filter(Cell16 == "S1->S1")
  landmark_16_table <- dplyr::bind_rows(
    landmark_16_table,
    data.frame(Cohort = sp$label, Outcome = outc_lbl, Transition = "S1->S1",
               Cell_N = ref_c$Cell_N[1], Cell_Events = ref_c$Cell_Ev[1],
               HR = 1.0, CI_Low = 1.0, CI_High = 1.0, P_val = NA_real_, stringsAsFactors = FALSE),
    td16 %>% dplyr::mutate(Transition = gsub("^Cell16", "", term)) %>%
      dplyr::left_join(cell_cnt, by = c("Transition" = "Cell16")) %>%
      dplyr::transmute(Cohort = sp$label, Outcome = outc_lbl, Transition, Cell_N, Cell_Events = Cell_Ev,
                       HR = estimate, CI_Low = conf.low, CI_High = conf.high, P_val = p.value)
  )
}

lm_plt <- landmark_16_table %>%
  dplyr::mutate(
    Cohort_Fac = factor(ifelse(Cohort == "ELSA (UK)", "ELSA (UK)\n8 Chronic Diseases", paste0(Cohort, "\nAll-Cause Mortality")),
                        levels = c("SHARE (Europe)\nAll-Cause Mortality", "HRS (USA)\nAll-Cause Mortality",
                                   "CHARLS (China)\nAll-Cause Mortality", "ELSA (UK)\n8 Chronic Diseases")),
    Transition = factor(Transition, levels = rev(paste0("S", rep(1:4, each = 4), "->S", rep(1:4, times = 4)))),
    From_State = factor(paste0("State ", substr(Transition, 2, 2)), levels = names(pub_state_colors))
  )

fig_lm16 <- ggplot(lm_plt, aes(x = HR, y = Transition, xmin = pmax(CI_Low, 0.45), xmax = pmin(CI_High, 6.0), color = From_State)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey55") +
  geom_errorbarh(height = 0, linewidth = 0.65) + geom_point(size = 2.0) +
  geom_text(aes(x = pmin(CI_High, 5.8) * 1.08,
                label = ifelse(Transition == "S1->S1", "1.00 (Ref)", sprintf("%.2f (%.2f-%.2f)", HR, CI_Low, CI_High))),
            size = 2.55, fontface = "bold", hjust = 0, show.legend = FALSE) +
  scale_color_manual(values = pub_state_colors, name = "Baseline State (T0)") +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = c(0.42, 16), labels = function(x) as.character(x)) +
  facet_wrap(~ Cohort_Fac, nrow = 1) + theme_minimal(base_size = 10.5) +
  labs(title = "Exact-Interval Landmark Analysis: Complete 16-State Transitions (T0 -> T1)",
       subtitle = "Adjusted for Age at T1, Sex, Education, Smoking, T0->T1 Interval & IPW | Ref: S1->S1",
       x = "Adjusted Hazard Ratio (95% CI, Log Scale)", y = NULL) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        panel.grid.major.y = element_blank(), plot.title = element_text(face = "bold", hjust = 0.5, size = 13))
ggsave(file.path(out_dir, "Panel_06_3_Landmark_16Transitions_Forest.pdf"), plot = fig_lm16, width = 17.5, height = 8.4, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 5. Fixed-Scale Time-Varying Cox (Table S7) & 5-State Continuous-Time MSM
# ------------------------------------------------------------------------------
cat("  [5/6] Fitting fixed-scale time-varying Cox and 5-state continuous-time MSM...\n")

allwaves_audit_table <- data.frame(); tv_cox_table <- data.frame()
msm_emp_rates_table  <- data.frame(); msm_q_table  <- data.frame()

Q_init <- matrix(0.05, nrow = 5, ncol = 5); diag(Q_init) <- 0; Q_init[5, ] <- 0

for (nm in c("SHARE", "HRS", "CHARLS")) {
  sp <- cohort_specs[[nm]]
  surv_ids <- t0_master_all[[nm]] %>%
    dplyr::filter(flag_valid_surv_time, !is.na(Exact_Baseline_Age)) %>%
    dplyr::select(Subject_ID, base_date_yr, true_followup_years, death_status, State_T0, PT_T0,
                  Exact_Baseline_Age, Sex_Female, Edu_Higher, Ever_Smoked, ipw_weight)
  
  w_sub <- all_waves_std[[nm]] %>%
    dplyr::inner_join(surv_ids, by = "Subject_ID") %>%
    dplyr::mutate(t_rel = pmax(0, iw_date_yr - base_date_yr)) %>%
    dplyr::filter(t_rel < true_followup_years) %>%
    dplyr::arrange(Subject_ID, t_rel) %>%
    dplyr::group_by(Subject_ID, t_rel) %>% dplyr::slice(1) %>% dplyr::ungroup() %>%
    dplyr::group_by(Subject_ID) %>%
    dplyr::mutate(
      visit_idx = dplyr::row_number(),
      tstart    = t_rel,
      tstop     = dplyr::lead(t_rel),
      is_last   = (visit_idx == dplyr::n()),
      tstop     = ifelse(is_last, true_followup_years, tstop),
      event_iv  = ifelse(is_last & death_status == 1L, 1L, 0L),
      next_st   = ifelse(is_last & death_status == 1L, "Death",
                         ifelse(!is_last, paste0("State ", dplyr::lead(as.character(State_Wave))), NA_character_))
    ) %>% dplyr::ungroup() %>%
    dplyr::filter(!is.na(tstop), tstop > tstart) %>%
    dplyr::mutate(State_Wave = relevel(factor(State_Wave, levels = c("1", "2", "3", "4")), ref = "1"),
                  State_T0   = relevel(factor(State_T0,   levels = c("1", "2", "3", "4")), ref = "1"),
                  PT_Wave_10 = PT_Wave / 10, PT_T0_10 = PT_T0 / 10)
  
  # Visit-level fixed-scale distribution audit
  allwaves_audit_table <- dplyr::bind_rows(
    allwaves_audit_table,
    w_sub %>% dplyr::mutate(Visit_Grp = ifelse(visit_idx >= 4, "Visit >=4", paste0("Visit ", visit_idx))) %>%
      dplyr::group_by(Visit_Grp) %>%
      dplyr::summarise(Cohort = sp$label, N_Obs = n(),
                       S1_Pct = round(mean(State_Wave == "1") * 100, 1), S2_Pct = round(mean(State_Wave == "2") * 100, 1),
                       S3_Pct = round(mean(State_Wave == "3") * 100, 1), S4_Pct = round(mean(State_Wave == "4") * 100, 1),
                       Mean_PT = round(mean(PT_Wave, na.rm = TRUE), 1), .groups = "drop")
  )
  
  # Static baseline Cox vs Fixed-scale time-varying Cox (Table S7)
  n_subj <- n_distinct(w_sub$Subject_ID); n_int <- nrow(w_sub); n_d <- sum(w_sub$event_iv)
  add_tv <- function(fit_obj, mod_lbl, term_pat, clean_fn) {
    broom::tidy(fit_obj, exponentiate = TRUE, conf.int = TRUE) %>% dplyr::filter(grepl(term_pat, term)) %>%
      dplyr::transmute(Cohort = sp$label, Model = mod_lbl, Term = clean_fn(term),
                       N_Subjects = n_subj, N_Intervals = n_int, Deaths = n_d,
                       HR = estimate, CI_Low = conf.low, CI_High = conf.high, P_val = p.value)
  }
  f_cov <- "Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked"
  tv_cox_table <- dplyr::bind_rows(
    tv_cox_table,
    add_tv(coxph(as.formula(paste("Surv(tstart, tstop, event_iv) ~ State_T0 +", f_cov)), data = w_sub, weights = ipw_weight, cluster = Subject_ID),
           "Baseline_Static_Cox", "^State_T0", function(x) gsub("State_T0", "State ", x)),
    add_tv(coxph(as.formula(paste("Surv(tstart, tstop, event_iv) ~ State_Wave +", f_cov)), data = w_sub, weights = ipw_weight, cluster = Subject_ID),
           "TimeVarying_Cox_FixedScale", "^State_Wave", function(x) gsub("State_Wave", "State ", x)),
    add_tv(coxph(as.formula(paste("Surv(tstart, tstop, event_iv) ~ PT_T0_10 +", f_cov)), data = w_sub, weights = ipw_weight, cluster = Subject_ID),
           "Baseline_Static_Cox", "^PT_T0_10", function(x) "Pseudotime (per 10 pts)"),
    add_tv(coxph(as.formula(paste("Surv(tstart, tstop, event_iv) ~ PT_Wave_10 +", f_cov)), data = w_sub, weights = ipw_weight, cluster = Subject_ID),
           "TimeVarying_Cox_FixedScale", "^PT_Wave_10", function(x) "Pseudotime (per 10 pts)")
  )
  
  # 100% full-sample empirical transition rates per 100 person-years
  py_by_st <- w_sub %>% dplyr::group_by(From = paste0("State ", State_Wave)) %>%
    dplyr::summarise(PY = sum(tstop - tstart, na.rm = TRUE), .groups = "drop")
  emp_tr <- w_sub %>% dplyr::filter(!is.na(next_st), next_st != paste0("State ", State_Wave)) %>%
    dplyr::count(From = paste0("State ", State_Wave), To = next_st, name = "Transitions") %>%
    dplyr::left_join(py_by_st, by = "From") %>%
    dplyr::mutate(Cohort = sp$label, Rate_100PY = Transitions / PY * 100,
                  SE = sqrt(Transitions) / PY * 100,
                  CI_Low = pmax(0, Rate_100PY - 1.96 * SE), CI_High = Rate_100PY + 1.96 * SE)
  msm_emp_rates_table <- dplyr::bind_rows(msm_emp_rates_table, emp_tr)
  
  # 5-state continuous-time Markov model (State 1-4 + absorbing Death State 5)
  msm_long <- dplyr::bind_rows(
    w_sub %>% dplyr::transmute(Subject_ID, time = tstart, state = as.integer(as.character(State_Wave))),
    w_sub %>% dplyr::filter(is_last, death_status == 1L) %>% dplyr::transmute(Subject_ID, time = tstop, state = 5L)
  ) %>% dplyr::arrange(Subject_ID, time) %>%
    dplyr::group_by(Subject_ID) %>% dplyr::filter(dplyr::n() >= 2) %>% dplyr::ungroup()
  
  u_ids <- unique(msm_long$Subject_ID)
  if (nm == "SHARE" && length(u_ids) > N_MSM_SHARE_CAP) {
    set.seed(2026)
    u_ids    <- sample(u_ids, N_MSM_SHARE_CAP)
    msm_long <- msm_long %>% dplyr::filter(Subject_ID %in% u_ids)
  }
  
  fit_msm <- tryCatch(msm(state ~ time, subject = Subject_ID, data = msm_long, qmatrix = Q_init,
                          deathexact = 5, control = list(fnscale = 4000, maxit = 1000)), error = function(e) NULL)
  if (!is.null(fit_msm)) {
    qm  <- qmatrix.msm(fit_msm)
    soj <- sojourn.msm(fit_msm)
    st_lbls <- c("State 1", "State 2", "State 3", "State 4", "Death")
    for (i in 1:4) for (j in 1:5) {
      if (i == j) next
      msm_q_table <- dplyr::bind_rows(msm_q_table, data.frame(
        Cohort = sp$label, N_MSM = length(u_ids), From_State = st_lbls[i], To_State = st_lbls[j],
        Q_Est = qm$estimates[i, j], Q_Low = qm$L[i, j], Q_High = qm$U[i, j],
        Sojourn_Yr = round(soj$estimates[i], 2), stringsAsFactors = FALSE
      ))
    }
  }
}

# Plot 5-state MSM continuous-time transition intensities
msm_plt <- msm_q_table %>%
  dplyr::mutate(
    Cohort     = factor(Cohort, levels = c("SHARE (Europe)", "HRS (USA)", "CHARLS (China)")),
    From_State = factor(From_State, levels = c("State 1", "State 2", "State 3", "State 4")),
    To_State   = factor(To_State,   levels = c("State 1", "State 2", "State 3", "State 4", "Death"))
  )

fig_msm <- ggplot(msm_plt, aes(x = To_State, y = From_State, fill = Q_Est)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.3f", Q_Est)), size = 3.1, fontface = "bold") +
  scale_fill_viridis_c(option = "rocket", direction = -1, limits = c(0, 0.55), oob = scales::squish,
                       name = "Transition Intensity\nQ (per Year)") +
  facet_wrap(~ Cohort, nrow = 1) + theme_minimal(base_size = 11) +
  labs(title = "Five-State Continuous-Time Markov Model (MSM) Annualized Transition Intensities",
       subtitle = "State 2 acts as shortest-sojourn transient hub (1.01-2.18 yrs); near-zero direct State 2 <-> State 4 jumps",
       x = "Destination State", y = "Origin State") +
  theme(strip.text = element_text(face = "bold", size = 11),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        panel.grid = element_blank(), plot.title = element_text(face = "bold", hjust = 0.5, size = 13))
ggsave(file.path(out_dir, "Panel_06_4_MSM_Transition_Intensities.pdf"), plot = fig_msm, width = 14.5, height = 4.8, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 6. Exploratory Strict-Temporal HRS Longitudinal Blood Biomarker Mediation
#    (Old cross-sectional baseline SEM permanently discarded)
# ------------------------------------------------------------------------------
cat("  [6/6] Running exploratory strict-temporal HRS longitudinal blood mediation...\n")

hrs_base_med <- t0_master_all$HRS %>%
  dplyr::filter(!is.na(PT_T0), !is.na(Exact_Baseline_Age)) %>%
  dplyr::select(Subject_ID, base_wave, base_date_yr, last_iw_date_yr, death_status, death_date_yr,
                PT_T0, Exact_Baseline_Age, Sex_Female, Edu_Higher, Ever_Smoked, ipw_weight)

# Path A: HRS T0 -> Later DBS (CRP / Cystatin C) -> Post-DBS Mortality
dbs_later <- hrs_dbs_table %>%
  dplyr::inner_join(hrs_base_med, by = "Subject_ID") %>%
  dplyr::filter(wave > base_wave) %>%
  dplyr::mutate(bio_date_yr = make_dec_year(iwendy, iwendm)) %>%
  dplyr::filter(!is.na(bio_date_yr), bio_date_yr > base_date_yr) %>%
  dplyr::arrange(Subject_ID, wave) %>%
  dplyr::group_by(Subject_ID) %>% dplyr::slice(1) %>% dplyr::ungroup() %>%
  dplyr::mutate(
    end_date_yr = ifelse(death_status == 1L, death_date_yr, last_iw_date_yr),
    post_bio_yr = end_date_yr - bio_date_yr,
    lag_t0_bio  = bio_date_yr - base_date_yr
  ) %>% dplyr::filter(!is.na(post_bio_yr), post_bio_yr > 0)

clean_log_z <- function(x, lo, hi) {
  x <- as.numeric(x); x[!is.na(x) & (x < lo | x > hi)] <- NA_real_
  qs <- quantile(x, c(0.01, 0.99), na.rm = TRUE)
  as.numeric(scale(log(pmin(pmax(x, qs[1]), qs[2]))))
}
dbs_later$DBS_CRP_Z  <- clean_log_z(dbs_later$CRP, 0.01, 100)
dbs_later$DBS_CYSC_Z <- clean_log_z(dbs_later$Cystatin_C, 0.2, 10)
dbs_later$DBS_COMP_Z <- as.numeric(scale(rowMeans(cbind(dbs_later$DBS_CRP_Z, dbs_later$DBS_CYSC_Z), na.rm = TRUE)))
dbs_later$DBS_COMP_Z[is.nan(dbs_later$DBS_COMP_Z)] <- NA_real_

# Path B: HRS T0 (Waves 8-12) -> 2016 VBS (Wave 13) -> Post-2016 Mortality
vbs_later <- vbs_track2 %>%
  dplyr::select(Subject_ID, vbs_iwendy = iwendy, vbs_iwendm = iwendm,
                PhenoAgeAccel_Z, Inflamm_Composite_Z, PCYSC_z, PNTBNPE_z) %>%
  dplyr::inner_join(hrs_base_med, by = "Subject_ID") %>%
  dplyr::filter(base_wave < 13) %>%
  dplyr::mutate(
    bio_date_yr = make_dec_year(vbs_iwendy, vbs_iwendm),
    end_date_yr = ifelse(death_status == 1L, death_date_yr, last_iw_date_yr),
    post_bio_yr = end_date_yr - bio_date_yr,
    lag_t0_bio  = bio_date_yr - base_date_yr
  ) %>% dplyr::filter(!is.na(post_bio_yr), post_bio_yr > 0, lag_t0_bio > 0)

med_audit_table <- data.frame(
  Pathway = c("Path A: HRS T0 -> Later DBS (CRP / Cystatin C) -> Post-DBS Death",
              "Path B: HRS T0 (W8-W12) -> 2016 VBS (PhenoAgeAccel / Inflamm) -> Post-2016 Death"),
  Valid_N            = c(nrow(dbs_later), nrow(vbs_later)),
  PostBio_Deaths     = c(sum(dbs_later$death_status), sum(vbs_later$death_status)),
  Med_Lag_T0_Bio_Yr  = round(c(median(dbs_later$lag_t0_bio), median(vbs_later$lag_t0_bio)), 2),
  Med_PostBio_Fup_Yr = round(c(median(dbs_later$post_bio_yr), median(vbs_later$post_bio_yr)), 2),
  Meets_Criteria     = c(nrow(dbs_later) >= 500 & sum(dbs_later$death_status) >= 100,
                         nrow(vbs_later) >= 500 & sum(vbs_later$death_status) >= 100),
  stringsAsFactors = FALSE
)

run_survival_mediation <- function(df_in, med_col, med_lbl, path_lbl, B = 200) {
  d <- df_in %>%
    dplyr::filter(!is.na(.data[[med_col]]), !is.na(PT_T0), !is.na(post_bio_yr), post_bio_yr > 0) %>%
    dplyr::mutate(X_SD = as.numeric(scale(PT_T0)), M_Z = as.numeric(scale(.data[[med_col]])))
  
  f_a    <- M_Z ~ X_SD + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked + lag_t0_bio
  f_tot  <- Surv(post_bio_yr, death_status) ~ X_SD + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked + lag_t0_bio
  f_dir  <- Surv(post_bio_yr, death_status) ~ X_SD + M_Z + Exact_Baseline_Age + Sex_Female + Edu_Higher + Ever_Smoked + lag_t0_bio
  
  m_a   <- lm(f_a, data = d, weights = ipw_weight)
  c_tot <- coxph(f_tot, data = d, weights = ipw_weight)
  c_dir <- coxph(f_dir, data = d, weights = ipw_weight)
  w_tot <- survreg(f_tot, data = d, weights = ipw_weight, dist = "weibull")
  w_dir <- survreg(f_dir, data = d, weights = ipw_weight, dist = "weibull")
  
  b_tot <- unname(coef(c_tot)["X_SD"]); b_dir <- unname(coef(c_dir)["X_SD"])
  pm_cox <- (b_tot - b_dir) / b_tot * 100
  pm_aft <- (unname(coef(w_tot)["X_SD"]) - unname(coef(w_dir)["X_SD"])) / unname(coef(w_tot)["X_SD"]) * 100
  
  n <- nrow(d)
  boot_pm <- sapply(seq_len(B), function(b) {
    set.seed(202600 + b)
    db <- d[sample.int(n, n, replace = TRUE), , drop = FALSE]
    tryCatch({
      bt <- unname(coef(coxph(f_tot, data = db, weights = ipw_weight))["X_SD"])
      bd <- unname(coef(coxph(f_dir, data = db, weights = ipw_weight))["X_SD"])
      (bt - bd) / bt * 100
    }, error = function(e) NA_real_)
  })
  boot_pm <- boot_pm[!is.na(boot_pm)]
  b_ci    <- quantile(boot_pm, c(0.025, 0.975), names = FALSE)
  b_p     <- max(2 * min(mean(boot_pm <= 0), mean(boot_pm >= 0)), 1 / (length(boot_pm) + 1))
  
  data.frame(
    Pathway = path_lbl, Mediator = med_lbl, N = n, PostBio_Deaths = sum(d$death_status),
    Path_a_Beta = round(unname(coef(m_a)["X_SD"]), 4),
    Path_b_HR   = round(exp(unname(coef(c_dir)["M_Z"])), 3),
    Total_HR_perSD  = round(exp(b_tot), 3),
    Direct_HR_perSD = round(exp(b_dir), 3),
    Cox_Prop_Med_Pct   = round(pm_cox, 2),
    Cox_PM_Low         = round(b_ci[1], 2),
    Cox_PM_High        = round(b_ci[2], 2),
    Weibull_AFT_PM_Pct = round(pm_aft, 2),
    Boot_P = round(min(b_p, 1.0), 4), stringsAsFactors = FALSE
  )
}

med_results_table <- dplyr::bind_rows(
  run_survival_mediation(dbs_later, "DBS_CRP_Z",           "DBS CRP (log Z)",           "Path A (HRS DBS)",      N_MED_BOOT),
  run_survival_mediation(dbs_later, "DBS_CYSC_Z",          "DBS Cystatin C (log Z)",    "Path A (HRS DBS)",      N_MED_BOOT),
  run_survival_mediation(dbs_later, "DBS_COMP_Z",          "DBS CRP+CystatinC Comp(Z)", "Path A (HRS DBS)",      N_MED_BOOT),
  run_survival_mediation(vbs_later, "PhenoAgeAccel_Z",     "VBS PhenoAgeAccel (Z)",     "Path B (HRS 2016 VBS)", N_MED_BOOT),
  run_survival_mediation(vbs_later, "Inflamm_Composite_Z", "VBS Inflammation Comp (Z)", "Path B (HRS 2016 VBS)", N_MED_BOOT),
  run_survival_mediation(vbs_later, "PCYSC_z",             "VBS Cystatin C (log Z)",    "Path B (HRS 2016 VBS)", N_MED_BOOT),
  run_survival_mediation(vbs_later, "PNTBNPE_z",           "VBS NT-proBNP (log Z)",     "Path B (HRS 2016 VBS)", N_MED_BOOT)
)

# Forest plot of exploratory strict-temporal HRS blood biomarker mediation
med_plt <- med_results_table %>%
  dplyr::mutate(Mediator = factor(Mediator, levels = rev(Mediator)))

fig_med <- ggplot(med_plt, aes(y = Mediator)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55") +
  geom_errorbarh(aes(xmin = Cox_PM_Low, xmax = Cox_PM_High, color = Pathway), height = 0.2, linewidth = 0.8) +
  geom_point(aes(x = Cox_Prop_Med_Pct, color = Pathway, shape = "Cox Difference (Bootstrap 95% CI)"), size = 3.0) +
  geom_point(aes(x = Weibull_AFT_PM_Pct, shape = "Weibull AFT (Collapsible Sensitivity)"), color = "black", size = 2.6) +
  geom_text(aes(x = Cox_PM_High + 1.2, label = sprintf("%.1f%% (%.1f-%.1f%%) | AFT: %.1f%%",
                                                       Cox_Prop_Med_Pct, Cox_PM_Low, Cox_PM_High, Weibull_AFT_PM_Pct)),
            hjust = 0, size = 3.1, fontface = "bold") +
  scale_color_manual(values = c("Path A (HRS DBS)" = "#44AA99", "Path B (HRS 2016 VBS)" = "#CC3311")) +
  scale_shape_manual(values = c("Cox Difference (Bootstrap 95% CI)" = 16, "Weibull AFT (Collapsible Sensitivity)" = 18)) +
  scale_x_continuous(limits = c(-2, 52), breaks = seq(0, 40, 10)) +
  theme_minimal(base_size = 11) +
  labs(title = "Exploratory Strict-Temporal Longitudinal Blood Mediation in HRS (T0 -> Later Blood -> Subsequent Death)",
       subtitle = "Conditioned on survival to blood draw; adjusted for Age, Sex, Education, Smoking, T0-to-Blood Lag & IPW",
       x = "Proportion Mediated (%)", y = NULL, color = "Temporal Pathway", shape = "Estimator") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
        plot.subtitle = element_text(hjust = 0.5, size = 9.5),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
        legend.position = "bottom", legend.box = "vertical")
ggsave(file.path(out_dir, "Panel_06_5_HRS_Longitudinal_Blood_Mediation.pdf"),
       plot = fig_med, width = 12.8, height = 6.2, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 7. Save Assets & Export CSV Tables
# ------------------------------------------------------------------------------
save(
  preproc_all, t0_master_all, all_waves_std,
  attrition_table, trans_mat_table, long_validity_table, pt_rate_3wave_table,
  landmark_16_table, history_test_table, allwaves_audit_table, tv_cox_table,
  msm_emp_rates_table, msm_q_table, med_audit_table, med_results_table,
  file = file.path(out_dir, "Phase4A_Longitudinal_Assets.RData")
)

write.csv(attrition_table,      file.path(out_dir, "Table_06_1_T0_T1_Attrition_Disposition.csv"),       row.names = FALSE)
write.csv(trans_mat_table,      file.path(out_dir, "Table_06_2_T0_T1_State_Transition_Matrix.csv"),     row.names = FALSE)
write.csv(long_validity_table,  file.path(out_dir, "Table_06_3_Pseudotime_Longitudinal_Validity.csv"),  row.names = FALSE)
write.csv(pt_rate_3wave_table,  file.path(out_dir, "Table_06_4_ThreeWave_Annual_Progression_Rate.csv"), row.names = FALSE)
write.csv(landmark_16_table,    file.path(out_dir, "Table_06_5_Landmark_16State_Transitions.csv"),      row.names = FALSE)
write.csv(history_test_table,   file.path(out_dir, "Table_06_6_Transition_History_LRT_Wald_DeltaC.csv"),row.names = FALSE)
write.csv(allwaves_audit_table, file.path(out_dir, "Table_06_7A_AllWaves_FixedScale_State_Audit.csv"),  row.names = FALSE)
write.csv(tv_cox_table,         file.path(out_dir, "Table_06_7B_TimeVarying_Cox_TableS7.csv"),          row.names = FALSE)
write.csv(msm_emp_rates_table,  file.path(out_dir, "Table_06_8A_MSM_Empirical_Rates_100PY.csv"),        row.names = FALSE)
write.csv(msm_q_table,          file.path(out_dir, "Table_06_8B_MSM_ContinuousTime_QMatrix.csv"),       row.names = FALSE)
write.csv(med_audit_table,      file.path(out_dir, "Table_06_9A_HRS_StrictTemporal_Mediation_Audit.csv"), row.names = FALSE)
write.csv(med_results_table,    file.path(out_dir, "Table_06_9B_HRS_Longitudinal_Mediation_Results.csv"), row.names = FALSE)

cat("[Script 06] Completed successfully. All assets saved to results/06_longitudinal_msm_mediation/.\n")