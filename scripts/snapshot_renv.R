# Regenerate renv.lock for the master workflow and optional clonotype analysis.
#
#   Rscript scripts/snapshot_renv.R [extra library paths...]
#   RENV_PATHS_LOCKFILE=renv.codeocean.lock Rscript scripts/snapshot_renv.R
#
# Records the workflow and optional clonotype packages (plus their dependencies),
# taken from the active library paths, instead of a whole site library.

library(here)

pkgs <- c(
  # workflow + snapshot tooling
  "here", "renv", "BiocManager",
  # 03a-03c volcano plots
  "EnhancedVolcano", "ggrepel", "stringr", "tidyr", "dplyr", "ggplot2",
  # 04a-04c l2p pathway plots
  "l2p", "l2psupp", "magrittr", "RCurl", "plyr", "RColorBrewer", "scales",
  # 05 clonotype diversity (disabled by default; needs a compatible input object)
  "LymphoSeq", "ineq",
  # 06 TSCAN trajectories
  "Seurat", "SeuratObject", "SingleCellExperiment", "scran", "scater", "TSCAN", "mclust", "gridExtra",
  # 07 dual labeling
  "tibble", "ggExtra",
  # loaded at run time: ggsave() renders PNGs with ragg when installed
  "ragg", "dichromat"
)

libs <- c(commandArgs(trailingOnly = TRUE), .libPaths())
missing <- pkgs[!vapply(pkgs, function(p) nzchar(system.file(package = p, lib.loc = libs)), logical(1))]
if (length(missing)) stop("Not installed: ", paste(missing, collapse = ", "))

renv::snapshot(
  project  = here::here(),
  library  = libs,
  packages = pkgs,
  prompt   = FALSE
)
