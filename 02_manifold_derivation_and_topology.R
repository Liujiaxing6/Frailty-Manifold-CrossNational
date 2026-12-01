# ==============================================================================
# Script 02: Frailty Manifold Derivation (DDRTree), Cross-National Projection,
#            Independent De Novo Topology Validation & MICE (m=5) Sensitivity
#
# Inputs (from Script 01 in ./results/01_harmonization/ and ./data/):
#   - Stage0_Ready_For_DDRTree.RData
#   - Stage0_Baseline_and_Longitudinal_Matrix.RData
#   - Stage0_Revision_Assets.RData
#   - share.RData, hrs.RData, charls.RData, elsa.RData
#
# Outputs (written to ./results/02_manifold_topology/):
#   - Stage1_DDRTree_and_Projections.RData
#   - Phase2_Independent_Topology_Assets.RData
#   - CSV summary tables & publication-grade PDF figures
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(VGAM)
  library(monocle)
  library(ranger)
  library(mclust)
  library(vegan)
  library(igraph)
  library(spdep)
  library(survival)
  library(broom)
  library(mice)
  library(haven)
  library(patchwork)
})

data_dir <- "data"
in_dir   <- file.path("results", "01_harmonization")
out_dir  <- file.path("results", "02_manifold_topology")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

N_DERIV_SHARE <- 15000
N_DENOVO_EXT  <- 10000
N_MICE_MAXIT  <- 5

pub_state_colors <- c("1" = "#332288", "2" = "#44AA99", "3" = "#C99700", "4" = "#CC3311")

core_features <- c(
  "lgrip", "rgrip", "dressa", "batha", "eata", "beda", "toilta",
  "medsa", "moneya", "shopa", "mealsa", "chaira", "climsa",
  "lifta", "stoopa", "armsa", "dimea", "imrc", "dlrc"
)

zap_num <- function(x) suppressWarnings(as.numeric(haven::zap_labels(x)))

cat("[Script 02] Loading harmonized assets from Script 01...\n")
load(file.path(in_dir, "Stage0_Ready_For_DDRTree.RData"))
load(file.path(in_dir, "Stage0_Baseline_and_Longitudinal_Matrix.RData"))
load(file.path(in_dir, "Stage0_Revision_Assets.RData"))
for (f_raw in c("share.RData", "hrs.RData", "charls.RData", "elsa.RData")) {
  load(file.path(data_dir, f_raw))
}

# Helper functions: NMI and linear weighted Cohen's kappa
calc_nmi <- function(x, y) {
  ok <- !is.na(x) & !is.na(y)
  x <- as.character(x[ok]); y <- as.character(y[ok])
  n <- length(x); if (n == 0) return(NA_real_)
  tab <- table(x, y) / n
  px <- rowSums(tab); py <- colSums(tab)
  hx <- -sum(px[px > 0] * log(px[px > 0]))
  hy <- -sum(py[py > 0] * log(py[py > 0]))
  mi <- 0
  for (i in seq_len(nrow(tab))) {
    for (j in seq_len(ncol(tab))) {
      if (tab[i, j] > 0) mi <- mi + tab[i, j] * log(tab[i, j] / (px[i] * py[j]))
    }
  }
  if ((hx + hy) == 0) return(NA_real_)
  2 * mi / (hx + hy)
}

calc_weighted_kappa <- function(x, y, k = 4) {
  ok <- !is.na(x) & !is.na(y)
  x <- factor(as.integer(as.character(x[ok])), levels = 1:k)
  y <- factor(as.integer(as.character(y[ok])), levels = 1:k)
  O <- as.matrix(table(x, y))
  n <- sum(O); if (n == 0) return(NA_real_)
  O <- O / n
  E <- outer(rowSums(O), colSums(O))
  W <- abs(outer(1:k, 1:k, "-")) / (k - 1)
  denom <- sum(W * E)
  if (denom == 0) return(NA_real_)
  1 - sum(W * O) / denom
}

# Compute MST geodesic pseudotime from the lowest clinical burden principal node
compute_mst_geodesic_pt <- function(cds, burden_vec) {
  dim1 <- as.numeric(cds@reducedDimS[1, ])
  dim2 <- as.numeric(cds@reducedDimS[2, ])
  k_mat <- t(cds@reducedDimK)
  s_mat <- cbind(dim1, dim2)
  closest_v <- apply(s_mat, 1, function(pt) which.min((k_mat[, 1] - pt[1])^2 + (k_mat[, 2] - pt[2])^2))
  mst_g <- tryCatch(igraph::upgrade_graph(cds@minSpanningTree), error = function(e) cds@minSpanningTree)
  node_b <- tapply(burden_vec, closest_v, mean, na.rm = TRUE)
  root_v <- as.integer(names(node_b)[which.min(node_b)])
  pt_val <- as.numeric(igraph::distances(mst_g, v = root_v)[1, closest_v])
  pt_val[is.infinite(pt_val)] <- NA_real_
  if (cor(pt_val, burden_vec, method = "spearman", use = "complete.obs") < 0) {
    pt_val <- max(pt_val, na.rm = TRUE) - pt_val
  }
  list(dim1 = dim1, dim2 = dim2, pseudotime = pt_val)
}

# ------------------------------------------------------------------------------
# 1. SHARE Derivation Cohort DDRTree Embedding & Clinical State Alignment
# ------------------------------------------------------------------------------
cat("  [1/7] Running DDRTree manifold derivation in SHARE skeleton subset...\n")

set.seed(2026)
df_share_deriv <- share_ready %>%
  rename(Subject_ID = mergeid) %>%
  mutate(Subject_ID = as.character(Subject_ID), Cohort = "SHARE (Europe)") %>%
  sample_n(min(N_DERIV_SHARE, nrow(.)))

clean_ids   <- make.unique(df_share_deriv$Subject_ID)
expr_matrix <- t(as.matrix(df_share_deriv %>% dplyr::select(all_of(core_features))))
storage.mode(expr_matrix) <- "numeric"
colnames(expr_matrix) <- clean_ids

pheno_data <- as.data.frame(df_share_deriv %>% dplyr::select(-all_of(core_features)))
rownames(pheno_data) <- clean_ids
pd <- new("AnnotatedDataFrame", data = pheno_data)
fd <- new("AnnotatedDataFrame", data = data.frame(gene_short_name = core_features, row.names = core_features))

frailty_cds <- newCellDataSet(expr_matrix, phenoData = pd, featureData = fd, expressionFamily = VGAM::uninormal())
frailty_cds <- reduceDimension(frailty_cds, max_components = 2, method = "DDRTree", norm_method = "none")
frailty_cds <- suppressWarnings(orderCells(frailty_cds))

# Consolidate minor sub-branch if DDRTree yields >4 discrete states
state_vec <- as.numeric(as.character(pData(frailty_cds)$State))
if (max(state_vec, na.rm = TRUE) > 4) {
  state_vec[state_vec == 4] <- 3
  state_vec[state_vec > 4]  <- state_vec[state_vec > 4] - 1
}
pData(frailty_cds)$State <- factor(state_vec, levels = sort(unique(state_vec)))

derivation_res <- pData(frailty_cds)
derivation_res$dim1 <- as.numeric(frailty_cds@reducedDimS[1, ])
derivation_res$dim2 <- as.numeric(frailty_cds@reducedDimS[2, ])

expr_df <- as.data.frame(t(exprs(frailty_cds)))
expr_df$Row_ID <- rownames(expr_df)
derivation_res$Row_ID <- rownames(derivation_res)
heatmap_data <- derivation_res %>% left_join(expr_df, by = "Row_ID")

# Clinically align States 1 -> 4 (healthiest -> most severe) using functional burden
burden_share <- as.numeric(heatmap_data$dressa) + as.numeric(heatmap_data$batha) +
  as.numeric(heatmap_data$chaira) - as.numeric(heatmap_data$lgrip) - as.numeric(heatmap_data$rgrip)

st_ord_share <- data.frame(State = heatmap_data$State, burden = burden_share) %>%
  group_by(State) %>%
  summarise(mean_burden = mean(burden, na.rm = TRUE), .groups = "drop") %>%
  arrange(mean_burden)

map_share <- setNames(as.character(seq_len(nrow(st_ord_share))), as.character(st_ord_share$State))
heatmap_data$State <- factor(map_share[as.character(heatmap_data$State)], levels = c("1", "2", "3", "4"))
pData(frailty_cds)$State <- heatmap_data$State

# Align pseudotime polarity so higher values denote greater frailty severity
if (mean(heatmap_data$Pseudotime[heatmap_data$State == "1"], na.rm = TRUE) >
    mean(heatmap_data$Pseudotime[heatmap_data$State == "4"], na.rm = TRUE)) {
  heatmap_data$Pseudotime <- max(heatmap_data$Pseudotime, na.rm = TRUE) - heatmap_data$Pseudotime
  pData(frailty_cds)$Pseudotime <- heatmap_data$Pseudotime
}

# Train frozen Random Forest projection models on aligned SHARE derivation manifold
train_share_rf <- as.data.frame(heatmap_data)
for (col in core_features) train_share_rf[[col]] <- as.numeric(train_share_rf[[col]])

set.seed(2026)
rf_state_sh <- ranger(as.formula(paste("State ~",      paste(core_features, collapse = "+"))), data = train_share_rf, num.trees = 100, seed = 2026)
rf_pt_sh    <- ranger(as.formula(paste("Pseudotime ~", paste(core_features, collapse = "+"))), data = train_share_rf, num.trees = 100, seed = 2026)
rf_d1_sh    <- ranger(as.formula(paste("dim1 ~",       paste(core_features, collapse = "+"))), data = train_share_rf, num.trees = 100, seed = 2026)
rf_d2_sh    <- ranger(as.formula(paste("dim2 ~",       paste(core_features, collapse = "+"))), data = train_share_rf, num.trees = 100, seed = 2026)

project_onto_share <- function(df) {
  d <- as.data.frame(df)
  for (col in core_features) d[[col]] <- as.numeric(d[[col]])
  data.frame(
    Proj_State = factor(predictions(predict(rf_state_sh, data = d)), levels = c("1", "2", "3", "4")),
    Proj_PT    = as.numeric(predictions(predict(rf_pt_sh, data = d))),
    Proj_Dim1  = as.numeric(predictions(predict(rf_d1_sh, data = d))),
    Proj_Dim2  = as.numeric(predictions(predict(rf_d2_sh, data = d)))
  )
}

project_cohort_tbl <- function(df_ready, id_col, cohort_label) {
  pr <- project_onto_share(df_ready)
  data.frame(
    Cohort     = cohort_label,
    Subject_ID = as.character(df_ready[[id_col]]),
    dim1       = pr$Proj_Dim1,
    dim2       = pr$Proj_Dim2,
    State      = pr$Proj_State,
    Pseudotime = pr$Proj_PT,
    stringsAsFactors = FALSE
  )
}

all_projections <- bind_rows(
  project_cohort_tbl(share_ready,  "mergeid",  "SHARE (Europe)"),
  project_cohort_tbl(hrs_ready,    "hhidpn",   "HRS (USA)"),
  project_cohort_tbl(charls_ready, "ID",       "CHARLS (China)"),
  project_cohort_tbl(elsa_ready,   "idauniqc", "ELSA (UK)")
)

# Plot unified-palette SHARE manifold tree and cross-cohort projections
fig_tree <- ggplot(heatmap_data, aes(x = dim1, y = dim2, color = State)) +
  geom_point(size = 1.0, alpha = 0.75) +
  scale_color_manual(values = pub_state_colors, labels = paste("State", 1:4)) +
  theme_minimal(base_size = 12) +
  labs(title = "Universal Frailty Manifold (SHARE Derivation)",
       x = "DDRTree Component 1", y = "DDRTree Component 2", color = "State") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        panel.grid = element_blank(),
        axis.line = element_line(color = "black", linewidth = 0.5)) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))

ggsave(file.path(out_dir, "Panel_02_1_Manifold_Tree_UnifiedColor.pdf"),
       plot = fig_tree, width = 7, height = 5.2, device = cairo_pdf)

bg_sh <- heatmap_data %>% dplyr::select(dim1, dim2)
all_projections$Cohort <- factor(all_projections$Cohort,
                                 levels = c("SHARE (Europe)", "HRS (USA)", "CHARLS (China)", "ELSA (UK)"))

fig_cross <- ggplot() +
  geom_point(data = bg_sh, aes(x = dim1, y = dim2), color = "grey88", size = 0.4, alpha = 0.5) +
  geom_point(data = all_projections, aes(x = dim1, y = dim2, color = State), size = 0.5, alpha = 0.65) +
  scale_color_manual(values = pub_state_colors, labels = paste("State", 1:4)) +
  facet_wrap(~ Cohort, ncol = 2) +
  theme_minimal(base_size = 12) +
  labs(title = "Cross-National Manifold Projection",
       x = "DDRTree Component 1", y = "DDRTree Component 2", color = "State") +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        strip.text = element_text(face = "bold"),
        panel.grid = element_blank(),
        axis.line = element_line(color = "black", linewidth = 0.5)) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))

ggsave(file.path(out_dir, "Panel_02_2_Cross_Cohort_Projection_Aligned.pdf"),
       plot = fig_cross, width = 9.5, height = 7.5, device = cairo_pdf)

# Save Stage 1 core assets
rf_dim1 <- rf_d1_sh; rf_dim2 <- rf_d2_sh; rf_state <- rf_state_sh; rf_pt <- rf_pt_sh
save(frailty_cds, heatmap_data, all_projections, rf_dim1, rf_dim2, rf_state, rf_pt,
     file = file.path(out_dir, "Stage1_DDRTree_and_Projections.RData"))

# ------------------------------------------------------------------------------
# 2. Spatial Autocorrelation (Moran's I) & 10% Gaussian Noise Perturbation ARI
# ------------------------------------------------------------------------------
cat("  [2/7] Computing cross-cohort Moran's I and 10% Gaussian perturbation ARI...\n")

calc_moran_cohort <- function(proj_df, ready_df, id_col, cohort_label) {
  d_m <- proj_df %>%
    dplyr::filter(Cohort == cohort_label) %>%
    inner_join(ready_df %>% mutate(Subject_ID = as.character(.data[[id_col]])) %>%
                 dplyr::select(Subject_ID, all_of(core_features)), by = "Subject_ID")
  if (nrow(d_m) > 2500) {
    set.seed(123)
    d_m <- d_m %>% sample_n(2500)
  }
  coords_j <- jitter(cbind(d_m$dim1, d_m$dim2), factor = 0.0001)
  lw <- nb2listw(knn2nb(knearneigh(coords_j, k = 10)), style = "W")
  bind_rows(lapply(core_features, function(feat) {
    fv <- as.numeric(d_m[[feat]])
    if (var(fv, na.rm = TRUE) == 0) return(NULL)
    mt <- tryCatch(moran.test(fv, lw, randomisation = TRUE), error = function(e) NULL)
    if (is.null(mt)) return(NULL)
    data.frame(Cohort = cohort_label, Feature = feat,
               Morans_I = unname(mt$estimate[1]), P_value = mt$p.value, stringsAsFactors = FALSE)
  }))
}

all_moran_results <- bind_rows(
  calc_moran_cohort(all_projections, share_ready,  "mergeid",  "SHARE (Europe)"),
  calc_moran_cohort(all_projections, hrs_ready,    "hhidpn",   "HRS (USA)"),
  calc_moran_cohort(all_projections, charls_ready, "ID",       "CHARLS (China)"),
  calc_moran_cohort(all_projections, elsa_ready,   "idauniqc", "ELSA (UK)")
)

# 10% Gaussian noise perturbation test (100 iterations)
set.seed(999)
ari_values <- numeric(100)
train_pure <- train_share_rf[, core_features, drop = FALSE]
orig_st    <- train_share_rf$State

for (i in seq_len(100)) {
  noisy_df <- train_pure
  for (feat in core_features) {
    noisy_df[[feat]] <- noisy_df[[feat]] + rnorm(nrow(noisy_df), mean = 0, sd = 0.10 * sd(noisy_df[[feat]], na.rm = TRUE))
  }
  pred_st <- predictions(predict(rf_state_sh, data = noisy_df))
  ari_values[i] <- adjustedRandIndex(orig_st, pred_st)
}

ari_summary <- data.frame(
  Iterations = 100, Noise_SD_Ratio = 0.10,
  Mean_ARI = round(mean(ari_values), 4), SD_ARI = round(sd(ari_values), 4),
  Min_ARI  = round(min(ari_values), 4),  Max_ARI = round(max(ari_values), 4)
)

# ------------------------------------------------------------------------------
# 3. ELSA Public ONS Mortality Linkage Truncation Audit
# ------------------------------------------------------------------------------
cat("  [3/7] Auditing ELSA mortality death-year distribution...\n")
elsa_d_yrs <- followup_meta_list$ELSA$radyear_final[!is.na(followup_meta_list$ELSA$radyear_final)]
elsa_mortality_years <- as.data.frame(table(Death_Year = elsa_d_yrs), stringsAsFactors = FALSE) %>%
  rename(Deaths = Freq)

# ------------------------------------------------------------------------------
# 4. External Independent De Novo DDRTree Validation (HRS, CHARLS, ELSA)
# ------------------------------------------------------------------------------
cat("  [4/7] Running independent de novo DDRTree in HRS, CHARLS, and ELSA...\n")

run_denovo_ddrtree <- function(df_ready, id_col, cohort_label, n_sub = 10000) {
  cat(sprintf("    De novo DDRTree [%s] (n = %d)...\n", cohort_label, min(n_sub, nrow(df_ready))))
  set.seed(2026)
  df_sub <- as.data.frame(df_ready) %>%
    mutate(Subject_ID = as.character(.data[[id_col]])) %>%
    sample_n(min(n_sub, nrow(.)))
  
  clean_ids <- make.unique(df_sub$Subject_ID)
  expr_mat  <- t(as.matrix(df_sub[, core_features]))
  storage.mode(expr_mat) <- "numeric"
  colnames(expr_mat) <- clean_ids
  
  pd  <- new("AnnotatedDataFrame", data = data.frame(Subject_ID = df_sub$Subject_ID, row.names = clean_ids))
  fd  <- new("AnnotatedDataFrame", data = data.frame(gene_short_name = core_features, row.names = core_features))
  cds <- newCellDataSet(expr_mat, phenoData = pd, featureData = fd, expressionFamily = VGAM::uninormal())
  cds <- reduceDimension(cds, max_components = 2, method = "DDRTree", norm_method = "none")
  
  burden_dn <- as.numeric(df_sub$dressa) + as.numeric(df_sub$batha) +
    as.numeric(df_sub$chaira) - as.numeric(df_sub$lgrip) - as.numeric(df_sub$rgrip)
  geo_res <- compute_mst_geodesic_pt(cds, burden_dn)
  proj_sh <- project_onto_share(df_sub)
  
  sp_pt <- suppressWarnings(cor.test(geo_res$pseudotime, proj_sh$Proj_PT, method = "spearman"))
  pr_pt <- cor.test(geo_res$pseudotime, proj_sh$Proj_PT, method = "pearson")
  
  set.seed(2026)
  idx_proc <- sample.int(nrow(df_sub), min(3000, nrow(df_sub)))
  proc_test <- vegan::protest(
    X = cbind(proj_sh$Proj_Dim1[idx_proc], proj_sh$Proj_Dim2[idx_proc]),
    Y = cbind(geo_res$dim1[idx_proc], geo_res$dim2[idx_proc]),
    permutations = 999
  )
  
  sh_probs <- cumsum(prop.table(table(proj_sh$Proj_State)))
  q_cuts   <- quantile(geo_res$pseudotime, probs = c(0, sh_probs), na.rm = TRUE)
  q_cuts[1] <- q_cuts[1] - 1e-6; q_cuts[length(q_cuts)] <- q_cuts[length(q_cuts)] + 1e-6
  dn_pt_4tier <- cut(geo_res$pseudotime, breaks = unique(q_cuts), labels = FALSE, include.lowest = TRUE)
  
  res_row <- data.frame(
    Cohort                = cohort_label,
    N_DeNovo              = nrow(df_sub),
    Procrustes_r          = round(proc_test$t0, 4),
    Procrustes_P          = proc_test$signif,
    PT_Spearman_r         = round(unname(sp_pt$estimate), 4),
    PT_Pearson_r          = round(unname(pr_pt$estimate), 4),
    PT_Pearson_95CI       = sprintf("%.4f-%.4f", pr_pt$conf.int[1], pr_pt$conf.int[2]),
    PT4Tier_ARI           = round(adjustedRandIndex(dn_pt_4tier, proj_sh$Proj_State), 4),
    PT4Tier_NMI           = round(calc_nmi(dn_pt_4tier, proj_sh$Proj_State), 4),
    PT4Tier_WeightedKappa = round(calc_weighted_kappa(dn_pt_4tier, proj_sh$Proj_State, k = 4), 4),
    stringsAsFactors = FALSE
  )
  
  coords_df <- data.frame(
    Subject_ID    = df_sub$Subject_ID,
    DeNovo_Dim1   = geo_res$dim1,
    DeNovo_Dim2   = geo_res$dim2,
    DeNovo_PT     = geo_res$pseudotime,
    Proj_Dim1     = proj_sh$Proj_Dim1,
    Proj_Dim2     = proj_sh$Proj_Dim2,
    Proj_State    = proj_sh$Proj_State,
    Proj_PT       = proj_sh$Proj_PT,
    stringsAsFactors = FALSE
  )
  list(summary = res_row, coords = coords_df)
}

denovo_hrs    <- run_denovo_ddrtree(hrs_ready,    "hhidpn",   "HRS (USA)",      N_DENOVO_EXT)
denovo_charls <- run_denovo_ddrtree(charls_ready, "ID",       "CHARLS (China)", N_DENOVO_EXT)
denovo_elsa   <- run_denovo_ddrtree(elsa_ready,   "idauniqc", "ELSA (UK)",      N_DENOVO_EXT)

denovo_summary_table <- bind_rows(denovo_hrs$summary, denovo_charls$summary, denovo_elsa$summary)

# Plot independent de novo validation figure (aligned 2D + geodesic pseudotime)
dn_list <- list("HRS (USA)" = denovo_hrs, "CHARLS (China)" = denovo_charls, "ELSA (UK)" = denovo_elsa)
top_plots <- list(); bot_plots <- list()

for (co in names(dn_list)) {
  df_c <- dn_list[[co]]$coords
  sm_c <- dn_list[[co]]$summary
  pf   <- vegan::procrustes(X = cbind(df_c$Proj_Dim1, df_c$Proj_Dim2),
                            Y = cbind(df_c$DeNovo_Dim1, df_c$DeNovo_Dim2), symmetric = FALSE)
  df_c$Align_D1 <- pf$Yrot[, 1]; df_c$Align_D2 <- pf$Yrot[, 2]
  
  set.seed(2026)
  df_sub <- df_c %>% sample_n(min(4000, nrow(df_c)))
  top_plots[[co]] <- ggplot(df_sub, aes(x = Align_D1, y = Align_D2, color = Proj_State)) +
    geom_point(size = 0.55, alpha = 0.55) +
    scale_color_manual(values = pub_state_colors, name = "SHARE-Projected State", labels = paste("State", 1:4)) +
    theme_minimal(base_size = 11) +
    labs(title = co,
         subtitle = sprintf("De novo DDRTree (Procrustes r = %.3f, P = %.3f)", sm_c$Procrustes_r, sm_c$Procrustes_P),
         x = "Aligned Component 1", y = if (co == "HRS (USA)") "Aligned Component 2" else NULL) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5, size = 9.5),
          panel.grid = element_blank(), axis.line = element_line(color = "black", linewidth = 0.5)) +
    guides(color = guide_legend(override.aes = list(size = 3, alpha = 1)))
  
  df_pt <- df_c %>%
    filter(!is.na(DeNovo_PT), !is.na(Proj_PT)) %>%
    mutate(
      Proj_PT_100   = (Proj_PT   - min(Proj_PT))   / (max(Proj_PT)   - min(Proj_PT))   * 100,
      DeNovo_PT_100 = (DeNovo_PT - min(DeNovo_PT)) / (max(DeNovo_PT) - min(DeNovo_PT)) * 100
    )
  
  bot_plots[[co]] <- ggplot(df_pt, aes(x = Proj_PT_100, y = DeNovo_PT_100)) +
    geom_bin_2d(bins = 45) +
    geom_smooth(method = "lm", color = "#CC3311", linewidth = 1.0, se = FALSE) +
    scale_fill_viridis_c(option = "mako", direction = -1, trans = "log10", name = "Count") +
    coord_cartesian(xlim = c(0, 100), ylim = c(0, 100)) +
    theme_minimal(base_size = 11) +
    labs(subtitle = sprintf("Geodesic Pseudotime: Spearman rho = %.3f | Pearson r = %.3f",
                            sm_c$PT_Spearman_r, sm_c$PT_Pearson_r),
         x = "SHARE-Projected Pseudotime (0-100)",
         y = if (co == "HRS (USA)") "De Novo MST Pseudotime (0-100)" else NULL) +
    theme(plot.subtitle = element_text(hjust = 0.5, size = 9.5, face = "bold"),
          panel.grid = element_blank(), axis.line = element_line(color = "black", linewidth = 0.5))
}

fig_denovo <- (top_plots[[1]] | top_plots[[2]] | top_plots[[3]]) /
  (bot_plots[[1]] | bot_plots[[2]] | bot_plots[[3]]) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

ggsave(file.path(out_dir, "Panel_02_3_DeNovo_Independent_Validation.pdf"),
       plot = fig_denovo, width = 14, height = 8.2, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 5. Strict Zero-Overlap 19-Item External Clinical Profile Concordance
# ------------------------------------------------------------------------------
cat("  [5/7] Evaluating strict zero-overlap 19-item external clinical profiles...\n")

extra_map <- list(
  SHARE  = list(raw = share,  ready = share_ready,  id = "mergeid",  meta = followup_meta_list$SHARE,  label = "SHARE (Europe)",
                srh = "shlt", dep = "eurod",  dsight = "dsight", nsight = "nsight", hear = "hearing",
                fall = "fall_s", urine = "urinai", bmi = "bmi", vgact = "vgactx", mdact = "mdactx"),
  HRS    = list(raw = hrs,    ready = hrs_ready,    id = "hhidpn",   meta = followup_meta_list$HRS,    label = "HRS (USA)",
                srh = "shlt", dep = "cesd",   dsight = "dsight", nsight = "nsight", hear = "hearing",
                fall = "fall",   urine = "urinai", bmi = "bmi", vgact = "vgactx", mdact = "mdactx"),
  CHARLS = list(raw = charls, ready = charls_ready, id = "ID",       meta = followup_meta_list$CHARLS, label = "CHARLS (China)",
                srh = "srh",  dep = "cesd10", dsight = "eyesight_distance", nsight = "eyesight_close", hear = "hear",
                fall = "fall_down", urine = "urina", bmi = "bmi", vgact = "vgact_c", mdact = "mdact_c"),
  ELSA   = list(raw = elsa,   ready = elsa_ready,   id = "idauniqc", meta = followup_meta_list$ELSA,   label = "ELSA (UK)",
                srh = "shlt", dep = "cesd",   dsight = "dsight", nsight = "nsight", hear = "hearing",
                fall = "fall",   urine = "urinai", bmi = "mbmi", vgact = "vgactx_e", mdact = "mdactx_e")
)

extract_zero_overlap <- function(nm) {
  cfg <- extra_map[[nm]]
  d_ready <- as.data.frame(cfg$ready) %>% mutate(Subject_ID = as.character(.data[[cfg$id]]))
  d_ready$Proj_State <- project_onto_share(d_ready)$Proj_State
  
  df_raw <- cfg$raw
  df_raw$Subject_ID <- as.character(df_raw[[cfg$id]])
  df_raw$wave_num   <- zap_num(df_raw$wave)
  
  base_row <- df_raw %>%
    inner_join(cfg$meta %>% dplyr::select(Subject_ID, base_wave),
               by = c("Subject_ID", "wave_num" = "base_wave")) %>%
    group_by(Subject_ID) %>% slice(1) %>% ungroup() %>%
    inner_join(d_ready %>% dplyr::select(Subject_ID, Proj_State, ipw_weight), by = "Subject_ID")
  
  adl_ref <- rowSums(sapply(c("dressa", "batha", "eata", "beda", "toilta"),
                            function(v) ifelse(zap_num(base_row[[v]]) > 0, 1, 0)), na.rm = TRUE)
  
  out <- data.frame(Subject_ID = base_row$Subject_ID, Proj_State = base_row$Proj_State,
                    ipw_weight = as.numeric(base_row$ipw_weight), stringsAsFactors = FALSE)
  
  for (d in c("hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", "arthre", "psyche")) {
    rv <- zap_num(base_row[[d]])
    out[[paste0("dis_", d)]] <- ifelse(is.na(rv), NA_real_, ifelse(rv > 0, 1, 0))
  }
  cog_cols <- intersect(c("alzhe", "demene", "memrye", "alzdeme"), colnames(base_row))
  cmat <- sapply(cog_cols, function(v) zap_num(base_row[[v]]))
  if (is.null(dim(cmat))) cmat <- matrix(cmat, ncol = 1)
  out$dis_cog_any <- ifelse(rowSums(!is.na(cmat)) == 0, NA_real_, ifelse(rowSums(cmat > 0, na.rm = TRUE) > 0, 1, 0))
  
  rv <- zap_num(base_row[[cfg$srh]])
  rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
  rng <- range(rv, na.rm = TRUE)
  out$srh_poor <- if (!is.na(rd) && rd >= 0) (rv - rng[1]) / max(1, diff(rng)) else (rng[2] - rv) / max(1, diff(rng))
  
  rv <- zap_num(base_row[[cfg$dep]])
  out$depressive <- ifelse(is.na(rv), NA_real_, ifelse(rv >= ifelse(cfg$dep == "cesd10", 10, 4), 1, 0))
  
  for (sn in c("dsight", "nsight", "hear")) {
    rv <- zap_num(base_row[[cfg[[sn]]]])
    rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
    out[[paste0("sens_", sn)]] <- if (!is.na(rd) && rd >= 0) ifelse(rv >= 4, 1, 0) else ifelse(rv <= 2, 1, 0)
  }
  
  out$fall  <- ifelse(is.na(zap_num(base_row[[cfg$fall]])),  NA_real_, ifelse(zap_num(base_row[[cfg$fall]]) > 0, 1, 0))
  out$urine <- ifelse(is.na(zap_num(base_row[[cfg$urine]])), NA_real_, ifelse(zap_num(base_row[[cfg$urine]]) > 0, 1, 0))
  
  bmi_v <- zap_num(base_row[[cfg$bmi]]); bmi_v <- ifelse(bmi_v < 10 | bmi_v > 80, NA_real_, bmi_v)
  out$bmi_risk <- case_when(is.na(bmi_v) ~ NA_real_, bmi_v < 18.5 | bmi_v >= 30 ~ 1, bmi_v >= 25 ~ 0.5, TRUE ~ 0)
  
  code_inact <- function(col_a) {
    rv <- zap_num(base_row[[col_a]])
    rd <- suppressWarnings(cor(rv, adl_ref, use = "pairwise.complete.obs"))
    umax <- suppressWarnings(max(rv, na.rm = TRUE))
    if (umax <= 1) ifelse(is.na(rv), NA_real_, ifelse(rv == 0, 1, 0))
    else if (!is.na(rd) && rd >= 0) ifelse(is.na(rv), NA_real_, ifelse(rv >= umax, 1, 0))
    else ifelse(is.na(rv), NA_real_, ifelse(rv <= min(rv, na.rm = TRUE), 1, 0))
  }
  out$inact_vg <- code_inact(cfg$vgact)
  out$inact_md <- code_inact(cfg$mdact)
  
  ext_vars <- setdiff(colnames(out), c("Subject_ID", "Proj_State", "ipw_weight"))
  out_z <- out
  for (v in ext_vars) out_z[[v]] <- as.numeric(scale(out_z[[v]]))
  
  wmean_s <- function(x, w) { ok <- !is.na(x) & !is.na(w); if (sum(ok) == 0) NA_real_ else weighted.mean(x[ok], w[ok]) }
  mat_z <- out_z %>%
    group_by(Proj_State) %>%
    summarise(across(all_of(ext_vars), ~ wmean_s(., ipw_weight)), .groups = "drop") %>%
    arrange(Proj_State) %>% dplyr::select(-Proj_State) %>% as.matrix()
  
  mat_raw <- out %>%
    group_by(Proj_State) %>%
    summarise(N = n(), across(all_of(ext_vars), ~ wmean_s(., ipw_weight)), .groups = "drop") %>%
    arrange(Proj_State) %>% mutate(Cohort = cfg$label, .before = 1)
  
  list(mat_z = mat_z, mat_raw = mat_raw, vars = ext_vars)
}

zo_share  <- extract_zero_overlap("SHARE")
zo_hrs    <- extract_zero_overlap("HRS")
zo_charls <- extract_zero_overlap("CHARLS")
zo_elsa   <- extract_zero_overlap("ELSA")

zero_overlap_profiles <- bind_rows(zo_share$mat_raw, zo_hrs$mat_raw, zo_charls$mat_raw, zo_elsa$mat_raw)
zo_ext_list <- list("HRS (USA)" = zo_hrs, "CHARLS (China)" = zo_charls, "ELSA (UK)" = zo_elsa)
zero_overlap_concordance <- data.frame()

for (co in names(zo_ext_list)) {
  v_sh <- as.vector(zo_share$mat_z); v_co <- as.vector(zo_ext_list[[co]]$mat_z)
  ct_all <- cor.test(v_sh, v_co, method = "pearson")
  ct_sp  <- suppressWarnings(cor.test(v_sh, v_co, method = "spearman"))
  dis_idx <- grep("^dis_", zo_share$vars)
  ger_idx <- setdiff(seq_along(zo_share$vars), dis_idx)
  ct_dis  <- cor.test(as.vector(zo_share$mat_z[, dis_idx]), as.vector(zo_ext_list[[co]]$mat_z[, dis_idx]))
  ct_ger  <- cor.test(as.vector(zo_share$mat_z[, ger_idx]), as.vector(zo_ext_list[[co]]$mat_z[, ger_idx]))
  
  zero_overlap_concordance <- bind_rows(zero_overlap_concordance, data.frame(
    External_Cohort     = co,
    All19_ZeroOverlap_r = round(unname(ct_all$estimate), 4),
    All19_95CI          = sprintf("%.4f-%.4f", ct_all$conf.int[1], ct_all$conf.int[2]),
    All19_Spearman      = round(unname(ct_sp$estimate), 4),
    Only9_Diseases_r    = round(unname(ct_dis$estimate), 4),
    Only10_Geriatric_r  = round(unname(ct_ger$estimate), 4),
    stringsAsFactors = FALSE
  ))
}

build_zo_scatter <- function(zo_ext, co_label) {
  vn  <- zo_share$vars
  dom <- ifelse(grepl("^dis_", vn), "Physician-Diagnosed Diseases (9 items)",
                "Non-Manifold Geriatric Indicators (10 items)")
  data.frame(Cohort = co_label, Var = rep(vn, each = 4), Domain = rep(dom, each = 4),
             SHARE_Z = as.vector(zo_share$mat_z), Ext_Z = as.vector(zo_ext$mat_z), stringsAsFactors = FALSE)
}

zo_plot_df <- bind_rows(
  build_zo_scatter(zo_hrs,    "HRS (USA)"),
  build_zo_scatter(zo_charls, "CHARLS (China)"),
  build_zo_scatter(zo_elsa,   "ELSA (UK)")
)
lim_zo <- max(abs(c(zo_plot_df$SHARE_Z, zo_plot_df$Ext_Z)), na.rm = TRUE) * 1.08

zo_panels <- lapply(c("HRS (USA)", "CHARLS (China)", "ELSA (UK)"), function(co) {
  sub_z <- zo_plot_df %>% filter(Cohort == co)
  rr    <- zero_overlap_concordance %>% filter(External_Cohort == co)
  ggplot(sub_z, aes(x = SHARE_Z, y = Ext_Z)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey65") +
    geom_smooth(method = "lm", color = "black", fill = "grey75", alpha = 0.25, linewidth = 0.9) +
    geom_point(aes(color = Domain, shape = Domain), size = 2.5, alpha = 0.85) +
    scale_color_manual(values = c("Physician-Diagnosed Diseases (9 items)" = "#332288",
                                  "Non-Manifold Geriatric Indicators (10 items)" = "#CC3311")) +
    coord_fixed(ratio = 1, xlim = c(-lim_zo, lim_zo), ylim = c(-lim_zo, lim_zo)) +
    theme_minimal(base_size = 11) +
    labs(title = co,
         subtitle = sprintf("All 19 zero-overlap: r = %.3f (%s)\nDiseases: r = %.3f | Geriatric: r = %.3f",
                            rr$All19_ZeroOverlap_r, rr$All19_95CI, rr$Only9_Diseases_r, rr$Only10_Geriatric_r),
         x = "SHARE State Mean (Z-score)",
         y = if (co == "HRS (USA)") "External Cohort State Mean (Z-score)" else NULL,
         color = NULL, shape = NULL) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5, size = 9),
          panel.grid = element_blank(), axis.line = element_line(color = "black", linewidth = 0.5))
})

fig_zo <- (zo_panels[[1]] | zo_panels[[2]] | zo_panels[[3]]) +
  plot_layout(guides = "collect") & theme(legend.position = "bottom")

ggsave(file.path(out_dir, "Panel_02_4_ZeroOverlap_Concordance.pdf"),
       plot = fig_zo, width = 14, height = 5.0, device = cairo_pdf)

# ------------------------------------------------------------------------------
# 6. Frozen SHARE Preprocessing Sensitivity Analysis
# ------------------------------------------------------------------------------
cat("  [6/7] Running frozen SHARE preprocessing sensitivity analysis...\n")

apply_share_frozen_preproc <- function(raw_base_df) {
  mat_core <- raw_base_df %>% dplyr::select(all_of(core_features)) %>% mutate(across(everything(), zap_num))
  imp1 <- complete(mice(mat_core, m = 1, maxit = 1, method = "pmm", printFlag = FALSE, seed = 2026), 1)
  
  ry <- zap_num(raw_base_df$rabyear); ry[is.na(ry)] <- share_frozen_preproc$med_rabyear
  rg_raw <- zap_num(raw_base_df$ragender)
  sh_lvls <- share_frozen_preproc$gender_levels
  rg_aligned <- ifelse(is.na(rg_raw), share_frozen_preproc$med_ragender,
                       ifelse(rg_raw == 0 & !("0" %in% sh_lvls), as.numeric(sh_lvls[2]), rg_raw))
  rg_fac <- factor(rg_aligned, levels = sh_lvls)
  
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

frozen_preproc_summary <- data.frame()
frozen_preproc_hr_comp <- data.frame()

ext_cfg <- list(
  HRS    = list(base = hrs_base,    ready = hrs_ready,    id = "hhidpn",   meta = followup_meta_list$HRS,    label = "HRS (USA)",      has_mort = TRUE),
  CHARLS = list(base = charls_base, ready = charls_ready, id = "ID",       meta = followup_meta_list$CHARLS, label = "CHARLS (China)", has_mort = TRUE),
  ELSA   = list(base = elsa_base,   ready = elsa_ready,   id = "idauniqc", meta = followup_meta_list$ELSA,   label = "ELSA (UK)",      has_mort = FALSE)
)

for (nm in names(ext_cfg)) {
  ec <- ext_cfg[[nm]]
  proj_cohort <- project_onto_share(ec$ready); proj_cohort$Subject_ID <- as.character(ec$ready[[ec$id]])
  proj_froz   <- project_onto_share(apply_share_frozen_preproc(ec$base)); proj_froz$Subject_ID <- as.character(ec$base[[ec$id]])
  
  comp <- proj_cohort %>% inner_join(proj_froz, by = "Subject_ID", suffix = c("_CohortPre", "_FrozenPre"))
  frozen_preproc_summary <- bind_rows(frozen_preproc_summary, data.frame(
    Cohort                = ec$label,
    N                     = nrow(comp),
    Exact_State_Match_Pct = round(mean(comp$Proj_State_CohortPre == comp$Proj_State_FrozenPre) * 100, 2),
    ARI                   = round(adjustedRandIndex(comp$Proj_State_CohortPre, comp$Proj_State_FrozenPre), 4),
    Weighted_Kappa        = round(calc_weighted_kappa(comp$Proj_State_CohortPre, comp$Proj_State_FrozenPre, k = 4), 4),
    PT_Spearman_r         = round(cor(comp$Proj_PT_CohortPre, comp$Proj_PT_FrozenPre, method = "spearman"), 4),
    stringsAsFactors = FALSE
  ))
  
  if (ec$has_mort) {
    surv_comp <- comp %>%
      left_join(ec$ready %>% transmute(Subject_ID = as.character(.data[[ec$id]]),
                                       ragender   = factor(ifelse(is.na(ragender), 1, zap_num(ragender))),
                                       raeducl    = factor(ifelse(is.na(raeducl),  1, zap_num(raeducl))),
                                       smokev     = factor(ifelse(is.na(smokev),   0, zap_num(smokev))),
                                       ipw_weight = as.numeric(ipw_weight)), by = "Subject_ID") %>%
      inner_join(ec$meta %>% filter(flag_valid_surv_time) %>%
                   dplyr::select(Subject_ID, Exact_Baseline_Age, true_followup_years, death_status), by = "Subject_ID") %>%
      mutate(Proj_State_CohortPre = relevel(Proj_State_CohortPre, ref = "1"),
             Proj_State_FrozenPre = relevel(Proj_State_FrozenPre, ref = "1"))
    
    fit_c <- coxph(Surv(true_followup_years, death_status) ~ Proj_State_CohortPre + Exact_Baseline_Age + ragender + raeducl + smokev,
                   data = surv_comp, weights = ipw_weight)
    fit_f <- coxph(Surv(true_followup_years, death_status) ~ Proj_State_FrozenPre + Exact_Baseline_Age + ragender + raeducl + smokev,
                   data = surv_comp, weights = ipw_weight)
    
    tc <- tidy(fit_c, exponentiate = TRUE, conf.int = TRUE) %>% filter(grepl("Proj_State", term)) %>%
      mutate(State = gsub("Proj_State_CohortPre", "State ", term), Method = "Cohort_Specific_Preproc")
    tf <- tidy(fit_f, exponentiate = TRUE, conf.int = TRUE) %>% filter(grepl("Proj_State", term)) %>%
      mutate(State = gsub("Proj_State_FrozenPre", "State ", term), Method = "SHARE_Frozen_Preproc")
    
    frozen_preproc_hr_comp <- bind_rows(
      frozen_preproc_hr_comp,
      bind_rows(tc, tf) %>% transmute(
        Cohort = ec$label, Method, State,
        HR_95CI = sprintf("%.2f (%.2f-%.2f)", estimate, conf.low, conf.high),
        P_val   = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
      )
    )
  }
}

# ------------------------------------------------------------------------------
# 7. Cross-Cohort MICE (m=5) Rubin's Rules Sensitivity Analysis
# ------------------------------------------------------------------------------
cat("  [7/7] Running cross-cohort MICE (m=5) Rubin's rules sensitivity analysis...\n")

run_mice_m5_rubin <- function(base_df, ready_df, id_col, meta_df, cohort_label) {
  surv_base <- ready_df %>%
    transmute(
      Subject_ID   = as.character(.data[[id_col]]),
      ragender_num = zap_num(ragender),
      ragender     = factor(ifelse(is.na(ragender_num), 1, ragender_num)),
      raeducl      = factor(ifelse(is.na(raeducl), 1, zap_num(raeducl))),
      smokev       = factor(ifelse(is.na(smokev),  0, zap_num(smokev))),
      ipw_weight   = as.numeric(ipw_weight)
    ) %>%
    inner_join(meta_df %>% filter(flag_valid_surv_time) %>%
                 dplyr::select(Subject_ID, Exact_Baseline_Age, true_followup_years, death_status), by = "Subject_ID")
  
  m1_proj <- project_onto_share(ready_df); m1_proj$Subject_ID <- as.character(ready_df[[id_col]])
  df_m1   <- surv_base %>% inner_join(m1_proj %>% dplyr::select(Subject_ID, State = Proj_State), by = "Subject_ID")
  df_m1$State <- relevel(df_m1$State, ref = "1")
  fit_m1  <- coxph(Surv(true_followup_years, death_status) ~ State + Exact_Baseline_Age + ragender + raeducl + smokev,
                   data = df_m1, weights = ipw_weight)
  td_m1   <- tidy(fit_m1, exponentiate = TRUE, conf.int = TRUE) %>% filter(grepl("^State", term))
  
  b_mat  <- base_df %>% dplyr::select(all_of(core_features)) %>% mutate(across(everything(), zap_num))
  imp_m5 <- mice(b_mat, m = 5, maxit = N_MICE_MAXIT, method = "pmm", printFlag = FALSE, seed = 2026)
  
  b_ids  <- as.character(base_df[[id_col]])
  cov_ry <- zap_num(base_df$rabyear);  cov_ry[is.na(cov_ry)] <- median(cov_ry, na.rm = TRUE)
  cov_rg <- zap_num(base_df$ragender); cov_rg[is.na(cov_rg)] <- median(cov_rg, na.rm = TRUE)
  
  betas_m5 <- matrix(NA_real_, nrow = 5, ncol = 3, dimnames = list(NULL, c("State2", "State3", "State4")))
  vars_m5  <- matrix(NA_real_, nrow = 5, ncol = 3, dimnames = list(NULL, c("State2", "State3", "State4")))
  
  for (m_i in 1:5) {
    comp_i  <- as.data.frame(scale(complete(imp_m5, m_i)))
    resid_i <- comp_i
    for (v in core_features) {
      resid_i[[v]] <- as.numeric(scale(lm(comp_i[[v]] ~ cov_ry + as.factor(cov_rg))$residuals))
    }
    pr_i <- project_onto_share(resid_i); pr_i$Subject_ID <- b_ids
    df_i <- surv_base %>% inner_join(pr_i %>% dplyr::select(Subject_ID, State = Proj_State), by = "Subject_ID")
    df_i$State <- relevel(df_i$State, ref = "1")
    fit_i  <- coxph(Surv(true_followup_years, death_status) ~ State + Exact_Baseline_Age + ragender + raeducl + smokev,
                    data = df_i, weights = ipw_weight)
    sm_i   <- summary(fit_i)$coefficients
    se_col <- if ("robust se" %in% colnames(sm_i)) "robust se" else "se(coef)"
    for (st in c("State2", "State3", "State4")) {
      if (st %in% rownames(sm_i)) {
        betas_m5[m_i, st] <- sm_i[st, "coef"]
        vars_m5[m_i, st]  <- sm_i[st, se_col]^2
      }
    }
  }
  
  bind_rows(lapply(c("State2", "State3", "State4"), function(st) {
    q_bar   <- mean(betas_m5[, st], na.rm = TRUE)
    se_pool <- sqrt(mean(vars_m5[, st], na.rm = TRUE) + (1 + 1 / 5) * var(betas_m5[, st], na.rm = TRUE))
    hr_pool <- exp(q_bar)
    hr_m1   <- td_m1$estimate[td_m1$term == st]
    data.frame(
      Cohort                  = cohort_label,
      State                   = st,
      M1_HR_95CI              = sprintf("%.3f (%.3f-%.3f)", hr_m1, td_m1$conf.low[td_m1$term == st], td_m1$conf.high[td_m1$term == st]),
      M5_Rubin_HR_95CI        = sprintf("%.3f (%.3f-%.3f)", hr_pool, exp(q_bar - 1.96 * se_pool), exp(q_bar + 1.96 * se_pool)),
      Relative_Distortion_Pct = round(abs(hr_m1 - hr_pool) / hr_pool * 100, 2),
      stringsAsFactors = FALSE
    )
  }))
}

mice_m5_table <- bind_rows(
  run_mice_m5_rubin(share_base,  share_ready,  "mergeid", followup_meta_list$SHARE,  "SHARE (Europe)"),
  run_mice_m5_rubin(hrs_base,    hrs_ready,    "hhidpn",  followup_meta_list$HRS,    "HRS (USA)"),
  run_mice_m5_rubin(charls_base, charls_ready, "ID",      followup_meta_list$CHARLS, "CHARLS (China)")
)

# ------------------------------------------------------------------------------
# 8. Save Phase 2 Assets & Export Audit CSV Tables
# ------------------------------------------------------------------------------
save(
  rf_state_sh, rf_pt_sh, rf_d1_sh, rf_d2_sh,
  all_moran_results, ari_summary,
  elsa_mortality_years,
  denovo_hrs, denovo_charls, denovo_elsa, denovo_summary_table,
  zero_overlap_profiles, zero_overlap_concordance,
  frozen_preproc_summary, frozen_preproc_hr_comp,
  mice_m5_table,
  file = file.path(out_dir, "Phase2_Independent_Topology_Assets.RData")
)

write.csv(all_moran_results,        file.path(out_dir, "Table_02_Morans_I_Cross_Cohort.csv"),        row.names = FALSE)
write.csv(ari_summary,              file.path(out_dir, "Table_02_Perturbation_ARI_Summary.csv"),     row.names = FALSE)
write.csv(elsa_mortality_years,     file.path(out_dir, "Table_02_ELSA_Mortality_Years.csv"),         row.names = FALSE)
write.csv(denovo_summary_table,     file.path(out_dir, "Table_02_DeNovo_DDRTree_Concordance.csv"),   row.names = FALSE)
write.csv(zero_overlap_concordance, file.path(out_dir, "Table_02_ZeroOverlap_Concordance.csv"),      row.names = FALSE)
write.csv(zero_overlap_profiles,    file.path(out_dir, "Table_02_ZeroOverlap_State_Profiles.csv"),   row.names = FALSE)
write.csv(frozen_preproc_summary,   file.path(out_dir, "Table_02_Frozen_Preproc_Agreement.csv"),     row.names = FALSE)
write.csv(frozen_preproc_hr_comp,   file.path(out_dir, "Table_02_Frozen_Preproc_Mortality_HR.csv"),  row.names = FALSE)
write.csv(mice_m5_table,            file.path(out_dir, "Table_02_MICE_m5_Rubin_Sensitivity.csv"),    row.names = FALSE)

cat("[Script 02] Completed successfully. All assets saved to results/02_manifold_topology/.\n")