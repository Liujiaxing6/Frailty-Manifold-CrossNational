# ==============================================================================
# Script 01: Multi-Cohort Harmonization, IPW Balancing, Exact Follow-Up,
#            38-Item Rockwood FI, Blood Biomarkers & Longitudinal Wide Tables
#
# Inputs (user-supplied under cohort DUAs in ./data/):
#   - share.RData, hrs.RData, hrs_bio_merged.RData, charls.RData, elsa.RData
#
# Outputs (written to ./results/01_harmonization/):
#   - Stage0_Baseline_and_Longitudinal_Matrix.RData
#   - Stage0_Ready_For_DDRTree.RData
#   - Stage0_Revision_Assets.RData
#   - Summary audit CSV tables (flowchart, IPW SMD, exact follow-up, Rockwood
#     FI coding audit, biomarker unit audit, missingness, and 3-wave counts)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(haven)
  library(mice)
  library(tableone)
  library(survey)
})

data_dir <- "data"
out_dir  <- file.path("results", "01_harmonization")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("[Script 01] Starting multi-cohort harmonization, IPW, and asset extraction...\n")

# ------------------------------------------------------------------------------
# 0. Load Raw Harmonized Cohort Data & Define Core Variable Pools
# ------------------------------------------------------------------------------
required_files <- c("share.RData", "hrs.RData", "hrs_bio_merged.RData",
                    "charls.RData", "elsa.RData")
for (f in required_files) {
  fpath <- file.path(data_dir, f)
  if (!file.exists(fpath)) {
    stop(sprintf("Missing required data file: %s. See README.md for data access.", fpath))
  }
  load(fpath)
}

core_features <- c(
  "lgrip", "rgrip", "dressa", "batha", "eata", "beda", "toilta",
  "medsa", "moneya", "shopa", "mealsa", "chaira", "climsa",
  "lifta", "stoopa", "armsa", "dimea", "imrc", "dlrc"
)

covariates_pool <- c(
  "wave", "age", "sex", "education", "employment", "marital_status",
  "living_alone", "smokev", "drink", "ragender", "raeducl", "work", "rabyear"
)

disease_vars_pool <- c(
  "hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", "arthre", "psyche",
  "alzhe", "memrye", "demene", "alzdeme"
)

outcomes_pool <- c(
  "followup_time", "death_status", "incident_cvd", "incident_disability",
  "radyear", "radmonth", "iwstat"
)

zap_num <- function(x) {
  if (is.null(x)) return(NULL)
  suppressWarnings(as.numeric(haven::zap_labels(x)))
}

make_dec_year <- function(yr, mo) {
  yr_n <- zap_num(yr)
  mo_n <- zap_num(mo)
  mo_clean <- ifelse(!is.na(mo_n) & mo_n >= 1 & mo_n <= 12, mo_n, 6.5)
  ifelse(is.na(yr_n) | yr_n <= 0, NA_real_, yr_n + (mo_clean - 0.5) / 12)
}

# ------------------------------------------------------------------------------
# 1. Baseline Extraction & Prospective Incident Disease Indicators (Stage 0)
# ------------------------------------------------------------------------------
build_standard_matrix <- function(df, id_col) {
  target_cols <- c(id_col, covariates_pool, core_features, disease_vars_pool, outcomes_pool)
  df %>% dplyr::select(any_of(target_cols))
}

charls_clean  <- build_standard_matrix(charls, "ID")
hrs_clean     <- build_standard_matrix(hrs, "hhidpn")
hrs_bio_clean <- build_standard_matrix(hrs_bio_merged, "hhidpn")
share_clean   <- build_standard_matrix(share, "mergeid")
elsa_clean    <- build_standard_matrix(elsa, "idauniqc")

extract_baseline_and_incident <- function(df, id_col) {
  df_clean  <- df %>% mutate(across(where(~ !is.character(.)), zap_num))
  grip_vars <- intersect(colnames(df_clean), c("lgrip", "rgrip"))
  valid_rows <- df_clean %>% filter(rowSums(!is.na(dplyr::select(., all_of(grip_vars)))) >= 1)
  
  baseline_waves <- valid_rows %>%
    arrange(.data[[id_col]], wave) %>%
    group_by(.data[[id_col]]) %>%
    slice(1) %>%
    dplyr::select(all_of(id_col), base_wave = wave) %>%
    ungroup()
  
  last_waves <- df_clean %>%
    inner_join(baseline_waves, by = id_col) %>%
    filter(wave >= base_wave) %>%
    group_by(.data[[id_col]]) %>%
    summarise(last_wave = max(wave), .groups = "drop")
  
  exist_diseases <- intersect(disease_vars_pool, colnames(df_clean))
  df_baseline <- df_clean %>%
    inner_join(baseline_waves, by = id_col) %>%
    filter(wave == base_wave) %>%
    rename_with(~ paste0("base_", .), all_of(exist_diseases))
  
  df_fup_long <- df_clean %>%
    inner_join(baseline_waves, by = id_col) %>%
    filter(wave > base_wave) %>%
    dplyr::select(all_of(id_col), wave, all_of(exist_diseases)) %>%
    pivot_longer(cols = all_of(exist_diseases), names_to = "disease", values_to = "status")
  
  df_fup_status <- df_fup_long %>%
    group_by(.data[[id_col]], disease) %>%
    summarise(status = suppressWarnings(max(status, na.rm = TRUE)), .groups = "drop") %>%
    mutate(status = ifelse(is.infinite(status), NA_real_, status),
           disease = paste0("fup_", disease)) %>%
    pivot_wider(names_from = disease, values_from = status)
  
  df_fup_wave <- df_fup_long %>%
    filter(status == 1) %>%
    group_by(.data[[id_col]], disease) %>%
    summarise(incident_wave = min(wave), .groups = "drop") %>%
    mutate(disease = paste0("incident_wave_", disease)) %>%
    pivot_wider(names_from = disease, values_from = incident_wave)
  
  df_final <- df_baseline %>%
    left_join(df_fup_status, by = id_col) %>%
    left_join(df_fup_wave,   by = id_col) %>%
    left_join(last_waves,    by = id_col)
  
  fup_cols <- paste0("fup_", exist_diseases)
  for (col in fup_cols) {
    if (!(col %in% colnames(df_final))) df_final[[col]] <- 0
  }
  df_final <- df_final %>% mutate(across(all_of(fup_cols), ~ ifelse(is.na(.), 0, .)))
  
  for (d in exist_diseases) {
    fc <- paste0("fup_", d)
    ic <- paste0("incident_wave_", d)
    tc <- paste0("time_to_", d)
    df_final[[tc]] <- ifelse(df_final[[fc]] == 1 & !is.na(df_final[[ic]]),
                             (df_final[[ic]] - df_final$base_wave) * 2,
                             (df_final$last_wave - df_final$base_wave) * 2)
    df_final[[tc]] <- ifelse(df_final[[tc]] <= 0, 0.1, df_final[[tc]])
  }
  
  df_final %>% dplyr::select(-base_wave, -last_wave, -starts_with("incident_wave_"))
}

cat("  [1/6] Extracting baseline cohorts and longitudinal disease matrices...\n")
charls_base  <- extract_baseline_and_incident(charls_clean, "ID")
hrs_base     <- extract_baseline_and_incident(hrs_clean, "hhidpn")
hrs_bio_base <- extract_baseline_and_incident(hrs_bio_clean, "hhidpn")
share_base   <- extract_baseline_and_incident(share_clean, "mergeid")
elsa_base    <- extract_baseline_and_incident(elsa_clean, "idauniqc")

# ------------------------------------------------------------------------------
# 2. MICE (m=1) Imputation, Z-Standardization & Age/Sex Residualization
# ------------------------------------------------------------------------------
process_imputation_and_residualization <- function(df) {
  avail_cores <- intersect(core_features, colnames(df))
  df_cores    <- df %>% dplyr::select(all_of(avail_cores))
  
  imp_model       <- mice(df_cores, m = 1, maxit = 1, method = "pmm", printFlag = FALSE, seed = 2026)
  df_cores_scaled <- as.data.frame(scale(complete(imp_model, 1)))
  
  cov_rabyear  <- ifelse(is.na(df$rabyear),  median(df$rabyear,  na.rm = TRUE), df$rabyear)
  cov_ragender <- ifelse(is.na(df$ragender), median(df$ragender, na.rm = TRUE), df$ragender)
  
  df_cores_resid <- df_cores_scaled
  for (var in avail_cores) {
    fit <- lm(df_cores_scaled[[var]] ~ cov_rabyear + as.factor(cov_ragender))
    df_cores_resid[[var]] <- scale(fit$residuals)[, 1]
  }
  df_final <- df
  df_final[, avail_cores] <- df_cores_resid
  return(df_final)
}

cat("  [2/6] Performing MICE (m=1) imputation and age/sex residualization...\n")
charls_ready  <- process_imputation_and_residualization(charls_base)
hrs_ready     <- process_imputation_and_residualization(hrs_base)
hrs_bio_ready <- process_imputation_and_residualization(hrs_bio_base)
share_ready   <- process_imputation_and_residualization(share_base)
elsa_ready    <- process_imputation_and_residualization(elsa_base)

# ------------------------------------------------------------------------------
# 3. Stabilized IPW for Selection Bias & Covariate Balance Audit
# ------------------------------------------------------------------------------
cat("  [3/6] Computing stabilized IPW weights and covariate SMD balance...\n")
global_smd_summary <- data.frame()

generate_ipw_defense <- function(df_clean, df_ready, id_col, db_name) {
  first_wave_all <- df_clean %>%
    arrange(.data[[id_col]], wave) %>%
    group_by(.data[[id_col]]) %>%
    slice(1) %>%
    ungroup()
  
  target_vars <- c("ragender", "hibpe", "diabe", "rabyear", "age", "raeducl", "smokev")
  for (v in target_vars) {
    first_wave_all[[v]] <- if (v %in% colnames(first_wave_all)) zap_num(first_wave_all[[v]]) else NA_real_
  }
  
  first_wave_all$Included_Binary <- ifelse(first_wave_all[[id_col]] %in% df_ready[[id_col]], 1L, 0L)
  first_wave_all$age_calc <- ifelse(!is.na(first_wave_all$age), first_wave_all$age, 2012 - first_wave_all$rabyear)
  
  ipw_data <- first_wave_all %>%
    mutate(
      age_calc = ifelse(is.na(age_calc), median(age_calc, na.rm = TRUE), age_calc),
      ragender = ifelse(is.na(ragender), median(ragender, na.rm = TRUE), ragender),
      raeducl  = ifelse(is.na(raeducl),  median(raeducl,  na.rm = TRUE), raeducl),
      smokev   = ifelse(is.na(smokev),   median(smokev,   na.rm = TRUE), smokev),
      hibpe    = ifelse(is.na(hibpe),    median(hibpe,    na.rm = TRUE), hibpe),
      diabe    = ifelse(is.na(diabe),    median(diabe,    na.rm = TRUE), diabe)
    ) %>%
    mutate(
      Gender       = case_when(ragender == 1 ~ "Male", ragender %in% c(0, 2) ~ "Female", TRUE ~ "Unknown"),
      Education    = case_when(raeducl %in% c(1, 2) ~ "Lower Education", raeducl >= 3 ~ "Higher Education", TRUE ~ "Unknown"),
      Smoking      = case_when(smokev == 1 ~ "Ever Smoked", smokev == 0 ~ "Never Smoked", TRUE ~ "Unknown"),
      Hypertension = case_when(hibpe == 1 ~ "Yes", hibpe == 0 ~ "No", TRUE ~ "Unknown"),
      Diabetes     = case_when(diabe == 1 ~ "Yes", diabe == 0 ~ "No", TRUE ~ "Unknown"),
      Status       = factor(ifelse(Included_Binary == 1, "Included", "Excluded"), levels = c("Included", "Excluded"))
    ) %>%
    rename(Baseline_Age = age_calc)
  
  vars_to_check <- c("Baseline_Age", "Gender", "Education", "Smoking", "Hypertension", "Diabetes")
  cat_vars      <- c("Gender", "Education", "Smoking", "Hypertension", "Diabetes")
  
  suppressWarnings({
    tab_unw <- CreateTableOne(vars = vars_to_check, strata = "Status", data = ipw_data,
                              factorVars = cat_vars, addOverall = TRUE)
    smd_unw <- ExtractSmd(tab_unw)
  })
  
  ps_model <- glm(Included_Binary ~ Baseline_Age + factor(Gender) + factor(Education) +
                    factor(Smoking) + factor(Hypertension) + factor(Diabetes),
                  family = binomial(link = "logit"), data = ipw_data)
  p_score <- predict(ps_model, type = "response")
  p_inc   <- mean(ipw_data$Included_Binary == 1)
  
  ipw_data$ipw_weight <- ifelse(ipw_data$Included_Binary == 1, p_inc / p_score, (1 - p_inc) / (1 - p_score))
  ipw_data$ipw_weight <- pmin(pmax(ipw_data$ipw_weight, quantile(ipw_data$ipw_weight, 0.01)),
                              quantile(ipw_data$ipw_weight, 0.99))
  
  svy_design <- svydesign(ids = ~1, data = ipw_data, weights = ~ipw_weight)
  suppressWarnings({
    tab_w <- svyCreateTableOne(vars = vars_to_check, strata = "Status", data = svy_design, factorVars = cat_vars)
    smd_w <- ExtractSmd(tab_w)
  })
  
  for (v in rownames(smd_unw)) {
    global_smd_summary <<- bind_rows(global_smd_summary, data.frame(
      Cohort = db_name, Variable = v,
      Original_SMD = round(as.numeric(smd_unw[v, 1]), 4),
      IPW_Adjusted_SMD = round(as.numeric(smd_w[v, 1]), 4),
      stringsAsFactors = FALSE
    ))
  }
  
  df_ready %>%
    dplyr::select(-any_of("ipw_weight")) %>%
    left_join(ipw_data %>% filter(Included_Binary == 1) %>% dplyr::select(all_of(id_col), ipw_weight), by = id_col)
}

charls_ready  <- generate_ipw_defense(charls_clean, charls_ready, "ID",       "CHARLS")
hrs_ready     <- generate_ipw_defense(hrs_clean,    hrs_ready,    "hhidpn",   "HRS")
share_ready   <- generate_ipw_defense(share_clean,  share_ready,  "mergeid",  "SHARE")
elsa_ready    <- generate_ipw_defense(elsa_clean,   elsa_ready,   "idauniqc", "ELSA")
hrs_bio_ready <- hrs_bio_ready %>%
  dplyr::select(-any_of("ipw_weight")) %>%
  left_join(hrs_ready %>% dplyr::select(hhidpn, ipw_weight), by = "hhidpn")

get_flowchart_data <- function(df_clean, df_base, id_col, db_name) {
  total <- length(unique(df_clean[[id_col]]))
  inc   <- nrow(df_base)
  data.frame(Cohort = db_name, Initial_Sample_Size = total,
             Excluded_Missing_Baseline_Grip = total - inc, Final_Included_Sample = inc,
             stringsAsFactors = FALSE)
}

flow_df <- bind_rows(
  get_flowchart_data(share_clean,  share_base,  "mergeid",  "SHARE (Europe)"),
  get_flowchart_data(hrs_clean,    hrs_base,    "hhidpn",   "HRS (USA)"),
  get_flowchart_data(charls_clean, charls_base, "ID",       "CHARLS (China)"),
  get_flowchart_data(elsa_clean,   elsa_base,   "idauniqc", "ELSA (UK)")
)

role_matrix <- data.frame(
  Variable                    = c(core_features, "age", "sex", "education", "smoking", disease_vars_pool),
  Clinical_Domain             = c(rep("Phenotype Feature", length(core_features)),
                                  rep("Baseline Covariate", 4),
                                  rep("Chronic Morbidity", length(disease_vars_pool))),
  Used_in_Manifold_Derivation = c(rep("Yes", length(core_features)), rep("No", 4 + length(disease_vars_pool))),
  Used_as_Prognostic_Outcome  = c(rep("No", length(core_features) + 4), rep("Yes", length(disease_vars_pool))),
  Used_as_Model_Adjustment    = c(rep("No", length(core_features)), rep("Yes", 4), rep("No", length(disease_vars_pool))),
  stringsAsFactors = FALSE
)

save(charls_clean, hrs_clean, hrs_bio_clean, share_clean, elsa_clean,
     charls_base, hrs_base, hrs_bio_base, share_base, elsa_base,
     file = file.path(out_dir, "Stage0_Baseline_and_Longitudinal_Matrix.RData"))

save(charls_ready, hrs_ready, hrs_bio_ready, share_ready, elsa_ready,
     file = file.path(out_dir, "Stage0_Ready_For_DDRTree.RData"))

# ------------------------------------------------------------------------------
# 4. Exact Follow-Up Censoring, Inter-Wave Intervals & Standard 38-Item Rockwood FI
# ------------------------------------------------------------------------------
cat("  [4/6] Extracting exact follow-up dates and constructing 38-item Rockwood FI...\n")

cohort_cfg <- list(
  SHARE  = list(raw = share,  ready = share_ready,  base = share_base,
                id = "mergeid",  iwy = "iwy",    iwm = "iwm",    label = "SHARE (Europe)"),
  HRS    = list(raw = hrs,    ready = hrs_ready,    base = hrs_base,
                id = "hhidpn",   iwy = "iwendy", iwm = "iwendm", label = "HRS (USA)"),
  CHARLS = list(raw = charls, ready = charls_ready, base = charls_base,
                id = "ID",       iwy = "iwy",    iwm = "iwm",    label = "CHARLS (China)"),
  ELSA   = list(raw = elsa,   ready = elsa_ready,   base = elsa_base,
                id = "idauniqc", iwy = "iwindy", iwm = "iwindm", label = "ELSA (UK)")
)

extract_exact_followup <- function(cfg) {
  df <- cfg$raw
  id_c <- cfg$id
  df$Subject_ID <- as.character(df[[id_c]])
  df$wave_num   <- zap_num(df$wave)
  
  raw_yr <- if (cfg$iwy %in% colnames(df)) zap_num(df[[cfg$iwy]]) else rep(NA_real_, nrow(df))
  raw_mo <- if (cfg$iwm %in% colnames(df)) zap_num(df[[cfg$iwm]]) else rep(NA_real_, nrow(df))
  
  wave_yr_med <- data.frame(wave_num = df$wave_num, raw_yr = raw_yr) %>%
    group_by(wave_num) %>%
    summarise(wave_med_yr = median(raw_yr, na.rm = TRUE), .groups = "drop")
  
  df <- df %>% left_join(wave_yr_med, by = "wave_num")
  df$iw_yr_imputed <- is.na(raw_yr)
  df$iw_yr_final   <- ifelse(is.na(raw_yr), df$wave_med_yr, raw_yr)
  df$iw_date_yr    <- make_dec_year(df$iw_yr_final, raw_mo)
  
  grip_cols <- intersect(c("lgrip", "rgrip"), colnames(df))
  df$has_grip <- rowSums(!is.na(df[, grip_cols, drop = FALSE])) >= 1
  
  pheno_waves <- df %>%
    filter(has_grip) %>%
    arrange(Subject_ID, wave_num) %>%
    group_by(Subject_ID) %>%
    mutate(pheno_visit = row_number()) %>%
    ungroup()
  
  b1 <- pheno_waves %>% filter(pheno_visit == 1)
  get_col <- function(d, nm) if (nm %in% colnames(d)) zap_num(d[[nm]]) else rep(NA_real_, nrow(d))
  
  base_info <- data.frame(
    Subject_ID         = b1$Subject_ID,
    base_wave          = b1$wave_num,
    base_iwy           = b1$iw_yr_final,
    base_date_yr       = b1$iw_date_yr,
    base_yr_imputed    = b1$iw_yr_imputed,
    raw_age            = get_col(b1, "age"),
    ragey_e_val        = get_col(b1, "ragey_e"),
    rabyear_val        = get_col(b1, "rabyear"),
    radyear_val        = get_col(b1, "radyear"),
    radmonth_val       = get_col(b1, "radmonth"),
    stringsAsFactors   = FALSE
  ) %>%
    mutate(Exact_Baseline_Age = coalesce(raw_age, ragey_e_val, base_iwy - rabyear_val))
  
  t1_pheno_info <- pheno_waves %>%
    filter(pheno_visit == 2) %>%
    transmute(Subject_ID, t1_pheno_wave = wave_num, t1_pheno_iwy = iw_yr_final, t1_pheno_date_yr = iw_date_yr)
  
  t2_pheno_info <- pheno_waves %>%
    filter(pheno_visit == 3) %>%
    transmute(Subject_ID, t2_pheno_wave = wave_num, t2_pheno_iwy = iw_yr_final, t2_pheno_date_yr = iw_date_yr)
  
  all_post_base <- df %>%
    inner_join(base_info %>% dplyr::select(Subject_ID, base_wave, base_date_yr), by = "Subject_ID") %>%
    filter(wave_num >= base_wave)
  
  all_post_base$radyear_tmp  <- get_col(all_post_base, "radyear")
  all_post_base$radmonth_tmp <- get_col(all_post_base, "radmonth")
  
  last_iw_info <- all_post_base %>%
    group_by(Subject_ID) %>%
    summarise(
      n_total_waves_ge_base = n_distinct(wave_num),
      last_wave             = max(wave_num, na.rm = TRUE),
      last_iwy              = max(iw_yr_final, na.rm = TRUE),
      last_iw_date_yr       = max(iw_date_yr, na.rm = TRUE),
      radyear_any           = suppressWarnings(max(radyear_tmp, na.rm = TRUE)),
      radmonth_any          = suppressWarnings(max(radmonth_tmp, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    mutate(
      radyear_any  = ifelse(is.infinite(radyear_any)  | radyear_any <= 0, NA_real_, radyear_any),
      radmonth_any = ifelse(is.infinite(radmonth_any) | radmonth_any < 1 | radmonth_any > 12, NA_real_, radmonth_any)
    )
  
  exist_dis <- intersect(disease_vars_pool, colnames(df))
  dis_inc <- all_post_base %>%
    filter(wave_num > base_wave) %>%
    dplyr::select(Subject_ID, wave_num, iw_date_yr, all_of(exist_dis)) %>%
    mutate(across(all_of(exist_dis), zap_num)) %>%
    pivot_longer(cols = all_of(exist_dis), names_to = "disease", values_to = "status") %>%
    filter(status == 1) %>%
    group_by(Subject_ID, disease) %>%
    summarise(inc_date_yr = min(iw_date_yr, na.rm = TRUE), .groups = "drop") %>%
    mutate(inc_date_yr = ifelse(is.infinite(inc_date_yr), NA_real_, inc_date_yr)) %>%
    pivot_wider(names_from = disease, values_from = inc_date_yr, names_prefix = "inc_date_")
  
  meta <- base_info %>%
    left_join(t1_pheno_info, by = "Subject_ID") %>%
    left_join(t2_pheno_info, by = "Subject_ID") %>%
    left_join(last_iw_info,  by = "Subject_ID") %>%
    left_join(dis_inc,       by = "Subject_ID") %>%
    mutate(
      radyear_final           = coalesce(radyear_val, radyear_any),
      radmonth_final          = coalesce(radmonth_val, radmonth_any),
      death_status            = ifelse(!is.na(radyear_final) & radyear_final > 0, 1L, 0L),
      death_date_yr           = make_dec_year(radyear_final, radmonth_final),
      true_followup_years     = ifelse(death_status == 1L, death_date_yr - base_date_yr, last_iw_date_yr - base_date_yr),
      t0_to_t1_pheno_years    = t1_pheno_date_yr - base_date_yr,
      t1_to_t2_pheno_years    = t2_pheno_date_yr - t1_pheno_date_yr,
      landmark_followup_years = ifelse(is.na(t1_pheno_date_yr), NA_real_,
                                       ifelse(death_status == 1L, death_date_yr - t1_pheno_date_yr,
                                              last_iw_date_yr - t1_pheno_date_yr)),
      flag_death_le_base      = (death_status == 1L & !is.na(true_followup_years) & true_followup_years <= 0),
      flag_single_wave_alive  = (death_status == 0L & (n_total_waves_ge_base == 1 | (!is.na(true_followup_years) & true_followup_years <= 0))),
      flag_died_before_t1     = (death_status == 1L & is.na(t1_pheno_wave)),
      flag_valid_surv_time    = (!is.na(true_followup_years) & true_followup_years > 0)
    )
  
  for (d in exist_dis) {
    ic <- paste0("inc_date_", d)
    tc <- paste0("exact_time_to_", d)
    meta[[tc]] <- if (ic %in% colnames(meta)) {
      ifelse(!is.na(meta[[ic]]), meta[[ic]] - meta$base_date_yr, meta$true_followup_years)
    } else {
      meta$true_followup_years
    }
  }
  
  ready_ids <- as.character(cfg$ready[[id_c]])
  meta %>% filter(Subject_ID %in% ready_ids)
}

followup_meta_list    <- list()
followup_diag_summary <- data.frame()

for (nm in names(cohort_cfg)) {
  m_df <- extract_exact_followup(cohort_cfg[[nm]])
  followup_meta_list[[nm]] <- m_df
  
  vf  <- m_df$true_followup_years[m_df$flag_valid_surv_time]
  t01 <- m_df$t0_to_t1_pheno_years[!is.na(m_df$t0_to_t1_pheno_years) & m_df$t0_to_t1_pheno_years > 0]
  followup_diag_summary <- bind_rows(followup_diag_summary, data.frame(
    Cohort                    = cohort_cfg[[nm]]$label,
    Included_N                = nrow(m_df),
    Total_Deaths              = sum(m_df$death_status == 1L, na.rm = TRUE),
    Valid_Surv_N              = sum(m_df$flag_valid_surv_time, na.rm = TRUE),
    Valid_Surv_Deaths         = sum(m_df$flag_valid_surv_time & m_df$death_status == 1L, na.rm = TRUE),
    Flag_SingleWave_Alive     = sum(m_df$flag_single_wave_alive, na.rm = TRUE),
    Flag_Death_LE_Base        = sum(m_df$flag_death_le_base, na.rm = TRUE),
    Flag_Died_No_T1_Pheno     = sum(m_df$flag_died_before_t1, na.rm = TRUE),
    True_Fup_Median_IQR       = sprintf("%.2f (%.2f-%.2f)", median(vf, na.rm = TRUE),
                                        quantile(vf, 0.25, na.rm = TRUE), quantile(vf, 0.75, na.rm = TRUE)),
    T0_T1_Interval_Median_IQR = sprintf("%.2f (%.2f-%.2f)", median(t01, na.rm = TRUE),
                                        quantile(t01, 0.25, na.rm = TRUE), quantile(t01, 0.75, na.rm = TRUE)),
    stringsAsFactors = FALSE
  ))
}

# Standard 38-item Rockwood FI (>=80% non-missing rule) + 29-item No-Disease FI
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

build_rockwood_fi_cohort <- function(nm) {
  cfg  <- cohort_cfg[[nm]]
  vmap <- rockwood_extra_map[[nm]]
  meta <- followup_meta_list[[nm]] %>% dplyr::select(Subject_ID, base_wave)
  
  df_raw <- cfg$raw
  df_raw$Subject_ID <- as.character(df_raw[[cfg$id]])
  df_raw$wave_num   <- zap_num(df_raw$wave)
  
  base_row <- df_raw %>%
    inner_join(meta, by = c("Subject_ID", "wave_num" = "base_wave")) %>%
    group_by(Subject_ID) %>%
    slice(1) %>%
    ungroup()
  
  adl_ref <- rowSums(sapply(c("dressa", "batha", "eata", "beda", "toilta"),
                            function(v) ifelse(zap_num(base_row[[v]]) > 0, 1, 0)), na.rm = TRUE)
  sex_vec <- zap_num(base_row$ragender)
  
  fi_items   <- data.frame(Subject_ID = base_row$Subject_ID, stringsAsFactors = FALSE)
  audit_rows <- data.frame()
  
  add_item <- function(item_name, raw_vec, coded_vec, domain, note) {
    fi_items[[item_name]] <<- coded_vec
    r_adl <- suppressWarnings(cor(coded_vec, adl_ref, use = "pairwise.complete.obs"))
    audit_rows <<- bind_rows(audit_rows, data.frame(
      Cohort = nm, Item = item_name, Domain = domain,
      Raw_Min = suppressWarnings(min(raw_vec, na.rm = TRUE)),
      Raw_Max = suppressWarnings(max(raw_vec, na.rm = TRUE)),
      NonMiss_Pct = round(mean(!is.na(coded_vec)) * 100, 1),
      Deficit_Mean = round(mean(coded_vec, na.rm = TRUE), 3),
      Cor_with_ADL = round(r_adl, 3),
      Coding_Rule = note, stringsAsFactors = FALSE
    ))
  }
  
  # 16 functional / mobility / IADL items
  func_16 <- c("dressa", "batha", "eata", "beda", "toilta",
               "medsa", "moneya", "shopa", "mealsa", "phonea",
               "chaira", "climsa", "lifta", "stoopa", "armsa", "dimea")
  for (v in func_16) {
    if (v %in% colnames(base_row)) {
      rv <- zap_num(base_row[[v]])
      add_item(v, rv, ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0)), "Function_Mobility", ">0 => 1")
    }
  }
  
  # Sex-specific lowest-quintile maximum handgrip strength
  lg <- zap_num(base_row$lgrip); rg <- zap_num(base_row$rgrip)
  max_grip <- ifelse(is.na(lg) & is.na(rg), NA_real_, pmax(lg, rg, na.rm = TRUE))
  grip_def <- rep(NA_real_, length(max_grip))
  for (g in unique(na.omit(sex_vec))) {
    idx <- which(sex_vec == g & !is.na(max_grip))
    if (length(idx) > 20) grip_def[idx] <- ifelse(max_grip[idx] <= quantile(max_grip[idx], 0.20, na.rm = TRUE), 1, 0)
  }
  add_item("max_grip_low", max_grip, grip_def, "Objective_Strength", "Sex-specific <=Q20 => 1")
  
  # Lowest-quintile combined word recall + self-rated memory
  im <- zap_num(base_row$imrc); dl <- zap_num(base_row$dlrc)
  tot_recall <- ifelse(is.na(im) & is.na(dl), NA_real_,
                       ifelse(is.na(im), dl * 2, ifelse(is.na(dl), im * 2, im + dl)))
  add_item("cog_recall_low", tot_recall,
           ifelse(is.na(tot_recall), NA_real_, ifelse(tot_recall <= quantile(tot_recall, 0.20, na.rm = TRUE), 1, 0)),
           "Cognition", "Total recall <=Q20 => 1")
  
  if ("slfmem" %in% colnames(base_row)) {
    rv <- zap_num(base_row$slfmem)
    rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
    cv <- if (!is.na(rd) && rd >= 0) pmin(pmax((rv - 1) / 4, 0), 1) else pmin(pmax((5 - rv) / 4, 0), 1)
    add_item("slfmem", rv, cv, "Cognition", ifelse(!is.na(rd) && rd >= 0, "1-5 scaled", "1-5 reversed"))
  }
  
  # 9 physician-diagnosed chronic diseases
  for (d in c("hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", "arthre", "psyche")) {
    if (d %in% colnames(base_row)) {
      rv <- zap_num(base_row[[d]])
      add_item(paste0("dis_", d), rv, ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0)), "Chronic_Disease", ">0 => 1")
    }
  }
  cog_cols <- intersect(c("alzhe", "demene", "memrye", "alzdeme"), colnames(base_row))
  if (length(cog_cols) > 0) {
    cmat <- sapply(cog_cols, function(v) zap_num(base_row[[v]]))
    if (is.null(dim(cmat))) cmat <- matrix(cmat, ncol = 1)
    cv <- ifelse(rowSums(!is.na(cmat)) == 0, NA_real_, ifelse(rowSums(cmat > 0, na.rm = TRUE) > 0, 1, 0))
    add_item("dis_cognitive_any", cv, cv, "Chronic_Disease", "Any dementia/memory dis => 1")
  }
  
  # 10 extended geriatric deficits (SRH, depression, sensory, falls, incontinence, BMI, inactivity)
  rv <- zap_num(base_row[[vmap$srh]])
  rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
  rng <- range(rv, na.rm = TRUE)
  cv <- if (!is.na(rd) && rd >= 0) (rv - rng[1]) / max(1, diff(rng)) else (rng[2] - rv) / max(1, diff(rng))
  add_item("srh_poor", rv, cv, "General_Health", ifelse(!is.na(rd) && rd >= 0, "1-5 scaled", "1-5 reversed"))
  
  rv <- zap_num(base_row[[vmap$dep]])
  cut_dep <- ifelse(vmap$dep == "cesd10", 10, 4)
  add_item("depressive_sx", rv, ifelse(is.na(rv), NA_real_, ifelse(rv >= cut_dep, 1, 0)),
           "Mental_Health", sprintf("%s >= %d => 1", vmap$dep, cut_dep))
  
  for (sn in c("dsight", "nsight", "hear")) {
    rv <- zap_num(base_row[[vmap[[sn]]]])
    rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
    cv <- if (!is.na(rd) && rd >= 0) ifelse(rv >= 4, 1, 0) else ifelse(rv <= 2, 1, 0)
    add_item(paste0("sensory_", sn), rv, cv, "Sensory", ifelse(!is.na(rd) && rd >= 0, ">=4 => 1", "<=2 reversed => 1"))
  }
  
  for (gn in c("fall", "urine")) {
    rv <- zap_num(base_row[[vmap[[gn]]]])
    add_item(paste0("geriatric_", gn), rv, ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0)),
             "Geriatric_Syndrome", ">0 => 1")
  }
  
  rv <- zap_num(base_row[[vmap$bmi]])
  rv <- ifelse(rv < 10 | rv > 80, NA_real_, rv)
  cv <- case_when(is.na(rv) ~ NA_real_, rv < 18.5 | rv >= 30 ~ 1, rv >= 25 & rv < 30 ~ 0.5, TRUE ~ 0)
  add_item("bmi_risk", rv, cv, "Nutrition", "<18.5 or >=30 => 1; 25-30 => 0.5")
  
  for (an in c("vgact", "mdact")) {
    rv <- zap_num(base_row[[vmap[[an]]]])
    rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
    umax <- suppressWarnings(max(rv, na.rm = TRUE))
    cv <- if (umax <= 1) {
      ifelse(is.na(rv), NA_real_, ifelse(rv == 0, 1, 0))
    } else if (!is.na(rd) && rd >= 0) {
      ifelse(is.na(rv), NA_real_, ifelse(rv >= umax, 1, 0))
    } else {
      ifelse(is.na(rv), NA_real_, ifelse(rv <= min(rv, na.rm = TRUE), 1, 0))
    }
    add_item(paste0("inact_", an), rv, cv, "Physical_Activity", "Lowest activity => 1")
  }
  
  all_item_cols <- setdiff(colnames(fi_items), "Subject_ID")
  nodis_cols    <- all_item_cols[!grepl("^dis_", all_item_cols)]
  
  mat_all   <- as.matrix(fi_items[, all_item_cols, drop = FALSE])
  mat_nodis <- as.matrix(fi_items[, nodis_cols, drop = FALSE])
  n_av_all  <- rowSums(!is.na(mat_all))
  n_av_nd   <- rowSums(!is.na(mat_nodis))
  
  fi_out <- data.frame(
    Subject_ID             = fi_items$Subject_ID,
    Rockwood_N_Items_Avail = n_av_all,
    Rockwood_N_Items_Total = ncol(mat_all),
    Rockwood_FI            = ifelse(n_av_all >= ceiling(0.80 * ncol(mat_all)), rowSums(mat_all, na.rm = TRUE) / n_av_all, NA_real_),
    Rockwood_FI_NoDisease  = ifelse(n_av_nd  >= ceiling(0.80 * ncol(mat_nodis)), rowSums(mat_nodis, na.rm = TRUE) / n_av_nd, NA_real_),
    stringsAsFactors = FALSE
  )
  
  list(fi_df = fi_out, audit = audit_rows)
}

rockwood_fi_list   <- list()
rockwood_audit_all <- data.frame()
rockwood_summary   <- data.frame()

for (nm in names(cohort_cfg)) {
  res_r <- build_rockwood_fi_cohort(nm)
  rockwood_fi_list[[nm]] <- res_r$fi_df
  rockwood_audit_all <- bind_rows(rockwood_audit_all, res_r$audit)
  
  fi_v  <- res_r$fi_df$Rockwood_FI
  fi_nd <- res_r$fi_df$Rockwood_FI_NoDisease
  rockwood_summary <- bind_rows(rockwood_summary, data.frame(
    Cohort                 = cohort_cfg[[nm]]$label,
    Total_Items            = res_r$fi_df$Rockwood_N_Items_Total[1],
    Valid_Pct_80pctRule    = round(mean(!is.na(fi_v)) * 100, 1),
    Rockwood_FI_Median_IQR = sprintf("%.3f (%.3f-%.3f)", median(fi_v, na.rm = TRUE),
                                     quantile(fi_v, 0.25, na.rm = TRUE), quantile(fi_v, 0.75, na.rm = TRUE)),
    NoDis_FI_Median_IQR    = sprintf("%.3f (%.3f-%.3f)", median(fi_nd, na.rm = TRUE),
                                     quantile(fi_nd, 0.25, na.rm = TRUE), quantile(fi_nd, 0.75, na.rm = TRUE)),
    stringsAsFactors = FALSE
  ))
}

# ------------------------------------------------------------------------------
# 5. Extract Independent Blood Biomarker Panels (HRS DBS/VBS & CHARLS Blood16)
# ------------------------------------------------------------------------------
cat("  [5/6] Extracting HRS (DBS & 2016 VBS) and CHARLS (16-item) biomarker panels...\n")

hrs_dbs_vars      <- c("HbA1c", "HDL", "TCHO", "Cystatin_C", "CRP")
hrs_vbs_pheno9    <- c("PALB", "PCR", "PGLUFF", "PCRP", "PLYMP", "PALYM", "PMCV", "PRDW", "PALKP2", "PWBC")
hrs_vbs_extra     <- c("PIL6", "PTNFR1", "PIL10", "PIL1RA", "PTGF_BETA", "PCMVGE", "PCMVGINT",
                       "PNTBNPE", "PIGF1", "PDHEASE", "PCYSC", "PBUN", "PALT", "PAST", "PBILT",
                       "PHGB", "PHCT", "PPLT", "PFERTN", "PVD2", "PVD3",
                       "PMTDNACN", "PHCY", "PBDNF", "PCLUSTERIN")
hrs_bio_meta_cols <- c("hhidpn", "wave", "iwendy", "iwendm", "age", "ragey_e", "rabyear",
                       "ragender", "radyear", "PVBSWGTR", "PVBSWHY0WGT", "PFASTYN")

hrs_bio_df <- hrs_bio_merged %>%
  dplyr::select(any_of(c(hrs_bio_meta_cols, core_features, hrs_dbs_vars, hrs_vbs_pheno9, hrs_vbs_extra))) %>%
  mutate(Subject_ID = as.character(hhidpn)) %>%
  mutate(across(-Subject_ID, zap_num)) %>%
  filter(Subject_ID %in% as.character(hrs_ready$hhidpn))

hrs_dbs_avail <- intersect(hrs_dbs_vars, colnames(hrs_bio_df))
hrs_vbs_avail <- intersect(c(hrs_vbs_pheno9, hrs_vbs_extra), colnames(hrs_bio_df))

hrs_bio_df$has_dbs            <- rowSums(!is.na(hrs_bio_df[, hrs_dbs_avail, drop = FALSE])) >= 1
hrs_bio_df$has_vbs            <- rowSums(!is.na(hrs_bio_df[, hrs_vbs_avail, drop = FALSE])) >= 1
hrs_bio_df$has_same_wave_grip <- rowSums(!is.na(hrs_bio_df[, c("lgrip", "rgrip"), drop = FALSE])) >= 1

hrs_dbs_table <- hrs_bio_df %>% filter(has_dbs)
hrs_vbs_table <- hrs_bio_df %>% filter(has_vbs)

charls_bio_vars <- c("bl_crp", "bl_cysc", "bl_hbalc", "bl_glu", "bl_crea", "bl_bun",
                     "bl_hgb", "bl_hct", "bl_wbc", "bl_mcv", "bl_plt", "bl_cho",
                     "bl_tg", "bl_hdl", "bl_ldl", "bl_ua")
charls_bio_meta <- c("ID", "wave", "iwy", "iwm", "age", "rabyear", "ragender",
                     "radyear", "bl_fasting", "bloodweight")

charls_bio_table <- charls %>%
  dplyr::select(any_of(c(charls_bio_meta, core_features, charls_bio_vars))) %>%
  mutate(Subject_ID = as.character(ID)) %>%
  mutate(across(-Subject_ID, zap_num)) %>%
  filter(Subject_ID %in% as.character(charls_ready$ID))

charls_bio_avail <- intersect(charls_bio_vars, colnames(charls_bio_table))
charls_bio_table$has_blood          <- rowSums(!is.na(charls_bio_table[, charls_bio_avail, drop = FALSE])) >= 1
charls_bio_table$has_same_wave_grip <- rowSums(!is.na(charls_bio_table[, c("lgrip", "rgrip"), drop = FALSE])) >= 1
charls_bio_table <- charls_bio_table %>% filter(has_blood)

summarize_biomarkers <- function(df, vars, tag) {
  avail <- intersect(vars, colnames(df))
  bind_rows(lapply(avail, function(v) {
    x_ok <- df[[v]][!is.na(df[[v]])]
    if (length(x_ok) == 0) return(NULL)
    data.frame(
      Panel = tag, Variable = v, N_Valid = length(x_ok),
      Min = round(min(x_ok), 3), Q25 = round(quantile(x_ok, 0.25), 3),
      Median = round(median(x_ok), 3), Mean = round(mean(x_ok), 3),
      Q75 = round(quantile(x_ok, 0.75), 3), Max = round(max(x_ok), 3),
      stringsAsFactors = FALSE
    )
  }))
}

biomarker_unit_audit <- bind_rows(
  summarize_biomarkers(hrs_vbs_table, hrs_vbs_pheno9, "HRS_VBS_PhenoAge9"),
  summarize_biomarkers(hrs_vbs_table, c("PIL6", "PTNFR1", "PIL10", "PNTBNPE", "PIGF1", "PDHEASE",
                                        "PMTDNACN", "PHCY", "PBDNF"), "HRS_VBS_KeyPathways"),
  summarize_biomarkers(hrs_dbs_table, hrs_dbs_vars, "HRS_DBS"),
  summarize_biomarkers(charls_bio_table, charls_bio_vars, "CHARLS_Blood16")
)

# ------------------------------------------------------------------------------
# 6. Missingness Audit, Frozen SHARE Preprocessing & >=3-Wave Wide Tables
# ------------------------------------------------------------------------------
cat("  [6/6] Exporting missingness reports, frozen SHARE preproc, and 3-wave tables...\n")

missing_item_report     <- data.frame()
excluded_pattern_report <- data.frame()

for (nm in names(cohort_cfg)) {
  cfg    <- cohort_cfg[[nm]]
  df_raw <- cfg$raw
  df_raw$Subject_ID <- as.character(df_raw[[cfg$id]])
  df_raw$wave_num   <- zap_num(df_raw$wave)
  
  first_wave_all <- df_raw %>%
    arrange(Subject_ID, wave_num) %>%
    group_by(Subject_ID) %>%
    slice(1) %>%
    ungroup()
  
  inc_ids <- as.character(cfg$ready[[cfg$id]])
  first_wave_all$Included <- first_wave_all$Subject_ID %in% inc_ids
  
  inc_base_rows <- df_raw %>%
    inner_join(followup_meta_list[[nm]] %>% dplyr::select(Subject_ID, base_wave),
               by = c("Subject_ID", "wave_num" = "base_wave")) %>%
    group_by(Subject_ID) %>%
    slice(1) %>%
    ungroup()
  
  for (feat in core_features) {
    pct_all <- if (feat %in% colnames(first_wave_all)) round(mean(is.na(first_wave_all[[feat]])) * 100, 2) else NA_real_
    pct_inc <- if (feat %in% colnames(inc_base_rows))  round(mean(is.na(inc_base_rows[[feat]]))  * 100, 2) else NA_real_
    missing_item_report <- bind_rows(missing_item_report, data.frame(
      Cohort = cfg$label, Feature = feat,
      Missing_Pct_InitialAll = pct_all, Missing_Pct_IncludedBase = pct_inc,
      stringsAsFactors = FALSE
    ))
  }
  
  excl_df   <- first_wave_all %>% filter(!Included)
  miss_grip <- rowSums(!is.na(excl_df[, c("lgrip", "rgrip"), drop = FALSE])) == 0
  miss_adl  <- rowSums(!is.na(excl_df[, c("dressa", "batha", "eata", "beda", "toilta"), drop = FALSE])) == 0
  miss_cog  <- rowSums(!is.na(excl_df[, c("imrc", "dlrc"), drop = FALSE])) == 0
  
  excluded_pattern_report <- bind_rows(excluded_pattern_report, data.frame(
    Cohort               = cfg$label,
    Initial_N            = nrow(first_wave_all),
    Included_N           = sum(first_wave_all$Included),
    Excluded_N           = nrow(excl_df),
    Excl_Pct             = round(nrow(excl_df) / nrow(first_wave_all) * 100, 2),
    Excl_Miss_Grip_Pct   = round(mean(miss_grip) * 100, 1),
    Excl_Miss_AllADL_Pct = round(mean(miss_adl)  * 100, 1),
    Excl_Miss_AllCog_Pct = round(mean(miss_cog)  * 100, 1),
    stringsAsFactors = FALSE
  ))
}

# Lock frozen SHARE preprocessing parameters for end-to-end sensitivity analysis
share_core_mat <- share_base %>% dplyr::select(all_of(core_features)) %>% mutate(across(everything(), zap_num))
share_imp1     <- complete(mice(share_core_mat, m = 1, maxit = 1, method = "pmm", printFlag = FALSE, seed = 2026), 1)

share_med_rabyear  <- median(zap_num(share_base$rabyear),  na.rm = TRUE)
share_med_ragender <- median(zap_num(share_base$ragender), na.rm = TRUE)
cov_ry_sh <- ifelse(is.na(zap_num(share_base$rabyear)),  share_med_rabyear,  zap_num(share_base$rabyear))
cov_rg_sh <- factor(ifelse(is.na(zap_num(share_base$ragender)), share_med_ragender, zap_num(share_base$ragender)))

share_frozen_preproc <- list(
  med_rabyear    = share_med_rabyear,
  med_ragender   = share_med_ragender,
  gender_levels  = levels(cov_rg_sh),
  feature_params = list()
)

repro_cors <- numeric(length(core_features)); names(repro_cors) <- core_features
for (feat in core_features) {
  v_raw  <- share_imp1[[feat]]
  m_raw  <- mean(v_raw, na.rm = TRUE); s_raw <- sd(v_raw, na.rm = TRUE)
  v_sc   <- (v_raw - m_raw) / s_raw
  fit_lm <- lm(v_sc ~ cov_ry_sh + cov_rg_sh)
  m_res  <- mean(fit_lm$residuals, na.rm = TRUE); s_res <- sd(fit_lm$residuals, na.rm = TRUE)
  v_fin  <- (fit_lm$residuals - m_res) / s_res
  
  share_frozen_preproc$feature_params[[feat]] <- list(
    raw_mean = m_raw, raw_sd = s_raw, lm_coef = coef(fit_lm),
    resid_mean = m_res, resid_sd = s_res
  )
  repro_cors[feat] <- cor(v_fin, as.numeric(share_ready[[feat]]), use = "complete.obs")
}
cat(sprintf("  Frozen SHARE preprocessing verification: min Pearson r = %.6f\n", min(repro_cors)))

# Extract >=3-wave wide tables for 3-wave stationary RI-CLPM
riclpm_wide_list <- list()
riclpm_summary   <- data.frame()

for (nm in names(cohort_cfg)) {
  cfg    <- cohort_cfg[[nm]]
  df_raw <- cfg$raw
  df_raw$Subject_ID <- as.character(df_raw[[cfg$id]])
  df_raw$wave_num   <- zap_num(df_raw$wave)
  
  raw_yr <- if (cfg$iwy %in% colnames(df_raw)) zap_num(df_raw[[cfg$iwy]]) else rep(NA_real_, nrow(df_raw))
  raw_mo <- if (cfg$iwm %in% colnames(df_raw)) zap_num(df_raw[[cfg$iwm]]) else rep(NA_real_, nrow(df_raw))
  wmed   <- data.frame(wave_num = df_raw$wave_num, raw_yr = raw_yr) %>%
    group_by(wave_num) %>% summarise(wmed = median(raw_yr, na.rm = TRUE), .groups = "drop")
  df_raw <- df_raw %>% left_join(wmed, by = "wave_num")
  df_raw$iw_date_yr <- make_dec_year(ifelse(is.na(raw_yr), df_raw$wmed, raw_yr), raw_mo)
  
  grip_cols <- intersect(c("lgrip", "rgrip"), colnames(df_raw))
  df_valid <- df_raw %>%
    filter(Subject_ID %in% as.character(cfg$ready[[cfg$id]])) %>%
    filter(rowSums(!is.na(dplyr::select(., all_of(grip_cols)))) >= 1) %>%
    arrange(Subject_ID, wave_num) %>%
    group_by(Subject_ID) %>%
    mutate(visit_idx = row_number(), n_visits = n()) %>%
    ungroup() %>%
    filter(n_visits >= 3, visit_idx <= 3) %>%
    mutate(time_lbl = paste0("T", visit_idx - 1)) %>%
    dplyr::select(Subject_ID, time_lbl, wave_num, iw_date_yr, all_of(core_features)) %>%
    mutate(across(c(wave_num, iw_date_yr, all_of(core_features)), zap_num))
  
  df_wide <- df_valid %>%
    pivot_wider(id_cols = Subject_ID, names_from = time_lbl,
                values_from = c(wave_num, iw_date_yr, all_of(core_features)),
                names_sep = "_") %>%
    left_join(followup_meta_list[[nm]] %>% dplyr::select(Subject_ID, Exact_Baseline_Age, rabyear_val), by = "Subject_ID") %>%
    left_join(cfg$ready %>% transmute(Subject_ID = as.character(.data[[cfg$id]]),
                                      ragender   = zap_num(ragender),
                                      ipw_weight = as.numeric(ipw_weight)), by = "Subject_ID") %>%
    mutate(
      dt_T0_T1 = iw_date_yr_T1 - iw_date_yr_T0,
      dt_T1_T2 = iw_date_yr_T2 - iw_date_yr_T1
    )
  
  riclpm_wide_list[[nm]] <- df_wide
  riclpm_summary <- bind_rows(riclpm_summary, data.frame(
    Cohort       = cfg$label,
    N_GE3_Waves  = nrow(df_wide),
    T0_T1_Med_Yr = round(median(df_wide$dt_T0_T1, na.rm = TRUE), 2),
    T1_T2_Med_Yr = round(median(df_wide$dt_T1_T2, na.rm = TRUE), 2),
    stringsAsFactors = FALSE
  ))
}

# ------------------------------------------------------------------------------
# 7. Save Revision Assets & Export Audit Tables
# ------------------------------------------------------------------------------
save(
  followup_meta_list, followup_diag_summary,
  rockwood_fi_list, rockwood_audit_all, rockwood_summary,
  hrs_dbs_table, hrs_vbs_table, charls_bio_table, biomarker_unit_audit,
  missing_item_report, excluded_pattern_report,
  share_frozen_preproc, riclpm_wide_list, riclpm_summary,
  file = file.path(out_dir, "Stage0_Revision_Assets.RData")
)

write.csv(flow_df,                 file.path(out_dir, "Table_01_Study_Flowchart_Nodes.csv"),       row.names = FALSE)
write.csv(global_smd_summary,      file.path(out_dir, "Table_01_IPW_Covariate_Balance.csv"),     row.names = FALSE)
write.csv(role_matrix,             file.path(out_dir, "Table_01_Variable_Role_Matrix.csv"),      row.names = FALSE)
write.csv(followup_diag_summary,   file.path(out_dir, "Table_01_Exact_FollowUp_Diagnostics.csv"),row.names = FALSE)
write.csv(rockwood_summary,        file.path(out_dir, "Table_01_Rockwood_FI_Summary.csv"),       row.names = FALSE)
write.csv(rockwood_audit_all,      file.path(out_dir, "Table_01_Rockwood_FI_Coding_Audit.csv"),  row.names = FALSE)
write.csv(biomarker_unit_audit,    file.path(out_dir, "Table_01_Biomarker_Unit_Audit.csv"),      row.names = FALSE)
write.csv(missing_item_report,     file.path(out_dir, "Table_01_Missingness_By_Item.csv"),       row.names = FALSE)
write.csv(excluded_pattern_report, file.path(out_dir, "Table_01_Excluded_30433_Patterns.csv"),   row.names = FALSE)
write.csv(riclpm_summary,          file.path(out_dir, "Table_01_RICLPM_3Wave_Summary.csv"),      row.names = FALSE)

cat("[Script 01] Completed successfully. All assets saved to results/01_harmonization/.\n")