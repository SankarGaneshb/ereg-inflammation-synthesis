if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")

cran_pkgs <- c("Seurat", "dplyr", "ggplot2", "patchwork", "Matrix")
install.packages(setdiff(cran_pkgs, rownames(installed.packages())))

bioc_pkgs <- c("Biobase", "BiocGenerics", "ComplexHeatmap", "limma")
BiocManager::install(setdiff(bioc_pkgs, rownames(installed.packages())), update = FALSE)

if (!requireNamespace("CellChat", quietly = TRUE)) {
  devtools::install_github("jinworks/CellChat")
}
if (!requireNamespace("nichenetr", quietly = TRUE)) {
  devtools::install_github("saeyslab/nichenetr")
}
