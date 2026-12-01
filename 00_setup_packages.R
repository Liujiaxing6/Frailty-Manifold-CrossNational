# ==============================================================================
# Script 00: Environment Setup and Package Verification
# Description: Installs and verifies all CRAN and Bioconductor dependencies
#              required for the cross-national frailty manifold pipeline.
# ==============================================================================

cat("Checking and installing required CRAN and Bioconductor packages...\n")

cran_packages <- c(
  "dplyr", "tidyr", "tibble", "haven", "mice", "survey", "tableone",
  "ranger", "mclust", "vegan", "igraph", "spdep", "VGAM",
  "survival", "rms", "glmnet", "timeROC", "survIDINRI", "cmprsk",
  "sandwich", "lmtest", "broom", "meta", "msm", "lavaan",
  "ggplot2", "patchwork", "scales", "viridis", "pheatmap",
  "ggraph", "tidygraph", "ggalluvial", "ggrastr"
)

for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_packages <- c("Biobase", "monocle")
for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

# Verify Monocle v2 availability (required for DDRTree reversed graph embedding)
monocle_ver <- packageVersion("monocle")
cat(sprintf("Installed monocle version: %s\n", monocle_ver))
if (monocle_ver$major != 2) {
  warning("Monocle v2.x is required for DDRTree embedding. Please verify your Bioconductor installation.")
}

# Create standard directory placeholders if absent
dir.create("data", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
if (!file.exists("data/.gitkeep")) file.create("data/.gitkeep")
if (!file.exists("results/.gitkeep")) file.create("results/.gitkeep")

cat("Environment setup completed successfully.\n")