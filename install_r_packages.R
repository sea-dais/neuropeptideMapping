# R Package Installation Script
# Run in R or RStudio: source("install_r_packages.R")

cat("Installing required R packages for neuropeptide analysis...\n")

# CRAN packages
cran_packages <- c(
  "Seurat",
  "dplyr",
  "ggplot2",
  "tidyr",
  "patchwork",
  "Matrix",
  "devtools",
  "BiocManager"
)

cat("Installing CRAN packages...\n")
for (pkg in cran_packages) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    cat(paste("✓ Installed:", pkg, "\n"))
  } else {
    cat(paste("✓ Already installed:", pkg, "\n"))
  }
}

# Bioconductor packages
bioc_packages <- c(
  "ComplexHeatmap",
  "limma"
)

cat("\nInstalling Bioconductor packages...\n")
for (pkg in bioc_packages) {
  if (!require(pkg, character.only = TRUE)) {
    BiocManager::install(pkg, update = FALSE)
    cat(paste("✓ Installed:", pkg, "\n"))
  } else {
    cat(paste("✓ Already installed:", pkg, "\n"))
  }
}

# GitHub packages
cat("\nInstalling CellChat from GitHub...\n")
if (!require("CellChat", character.only = TRUE)) {
  devtools::install_github("sqjin/CellChat")
  cat("✓ Installed: CellChat\n")
} else {
  cat("✓ Already installed: CellChat\n")
}

# Optional: NeuronChat (if available)
cat("\nOptional: Installing NeuronChat...\n")
tryCatch({
  if (!require("NeuronChat", character.only = TRUE)) {
    devtools::install_github("Wei-BioMath/NeuronChat")
    cat("✓ Installed: NeuronChat\n")
  } else {
    cat("✓ Already installed: NeuronChat\n")
  }
}, error = function(e) {
  cat("⚠ NeuronChat installation failed (optional package)\n")
})

cat("\n" , rep("=", 60), "\n")
cat("R package installation complete!\n")
cat("Test by running: library(Seurat); library(CellChat)\n")
cat(rep("=", 60), "\n")
