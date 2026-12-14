#!/usr/bin/env Rscript
# Master workflow for the CCBR951 scRNA-seq analysis (local or Code Ocean).
#
#   Rscript run_all.R            # or ./run
#
# Each stage runs in a fresh R session. Scripts use here() paths
# (data/inputs, data/rds, results), so a temporary project folder is assembled
# that links code/inputs from this repository, Seurat objects from data/rds or
# a Code Ocean data asset under /data, and results/ to the results directory.
#
# Optional environment variables:
#   CCBR951_RDS                path to ccbr951_tscan_so_diet.rds
#   CCBR951_INPUTS             directory containing input CSVs
#   CCBR951_RESULTS            results directory (default: /results on Code Ocean, else ./results)
#   CCBR951_STAGES             comma-separated script prefixes to run instead of the defaults, e.g. "03a,07"
#   CCBR951_CONTINUE_ON_ERROR  set to 1 to run remaining stages after a failure

stages <- c(
  # "01_pseudobulk.R",           # disabled: Vb13_Va8_5 is FALSE for every cell in the diet RDS (0 cells)
  # "02_limma_T4C.R",            # disabled: needs the pseudobulk object from 01
  "03a_volcanoes_T4C.R",
  "03b_volcanoes_Bulk_Results.R",
  "03c_volcanoes_Vb6.R",
  "04a_l2p_vb6.R",
  "04b_l2p_vb6_all.R",
  "04c_l2p_vb6_all_pathways.R",
  # "05_clonotype_diversity.R",  # disabled: diet RDS lacks cell_interest and Likely_CellType
  "06_tscan.R",
  "07_dual_label.R"
  # 08_pseudotime_cytotoxic.R and 09_celltype_proportions_barplot.R are not part of this workflow
)
rds_stages <- c("01_pseudobulk.R", "05_clonotype_diversity.R", "06_tscan.R", "07_dual_label.R")
diet_name <- "ccbr951_tscan_so_diet.rds"

script_root <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else normalizePath(getwd())
}
root <- script_root()
on_code_ocean <- root == "/code" && dir.exists("/results")

all_scripts <- sort(list.files(file.path(root, "scripts"), pattern = "^[0-9].*\\.R$"))
sel <- Sys.getenv("CCBR951_STAGES")
if (nzchar(sel)) {
  prefixes <- trimws(strsplit(sel, ",")[[1]])
  stages <- unlist(lapply(prefixes, function(p) {
    hit <- all_scripts[startsWith(all_scripts, paste0(p, "_")) | all_scripts == p]
    if (length(hit) != 1) stop("CCBR951_STAGES: '", p, "' does not match exactly one script")
    hit
  }))
}
missing_scripts <- setdiff(stages, all_scripts)
if (length(missing_scripts)) stop("Missing scripts: ", paste(missing_scripts, collapse = ", "))

inputs <- Sys.getenv("CCBR951_INPUTS")
if (!nzchar(inputs)) {
  candidates <- file.path(root, "data", "inputs")
  if (on_code_ocean) candidates <- c(candidates, "/data/inputs")
  inputs <- candidates[dir.exists(candidates)][1]
}
if (is.na(inputs) || !dir.exists(inputs)) {
  stop("Input CSV directory not found. Put CSVs in data/inputs/ (or /data/inputs on Code Ocean), ",
       "or set CCBR951_INPUTS to their directory.")
}
inputs <- normalizePath(inputs, mustWork = TRUE)

results <- Sys.getenv("CCBR951_RESULTS",
                      if (on_code_ocean) "/results" else file.path(root, "results"))
for (d in c("figures", "tables", "logs")) dir.create(file.path(results, d), recursive = TRUE, showWarnings = FALSE)
results <- normalizePath(results)

# Seurat objects: repo data/rds first, then any data asset mounted under /data
rds_files <- list.files(file.path(root, "data", "rds"), pattern = "\\.rds$", full.names = TRUE)
# Only on Code Ocean: elsewhere /data can be a large shared filesystem. Assets are /data/<asset>/<file>.
if (on_code_ocean && dir.exists("/data")) {
  asset_dirs <- c("/data", list.dirs("/data", recursive = FALSE))
  rds_files <- c(rds_files, list.files(asset_dirs, pattern = "\\.rds$", full.names = TRUE))
}
rds_files <- rds_files[file.exists(rds_files)]
rds_files <- rds_files[!duplicated(basename(rds_files))]

diet <- Sys.getenv("CCBR951_RDS")
if (!nzchar(diet)) diet <- unname(rds_files[basename(rds_files) == diet_name][1])
if (any(stages %in% rds_stages) && (is.na(diet) || !file.exists(diet))) {
  stop(diet_name, " not found. Put it in data/rds/, attach it as a data asset under /data, or set CCBR951_RDS.")
}

work <- tempfile("ccbr951_work_")
dir.create(file.path(work, "data", "rds"), recursive = TRUE)
file.create(file.path(work, ".here"))
file.symlink(file.path(root, "scripts"), file.path(work, "scripts"))
file.symlink(file.path(root, "R"), file.path(work, "R"))
if (!file.symlink(inputs, file.path(work, "data", "inputs"))) {
  stop("Cannot link input CSV directory: ", inputs)
}
file.symlink(results, file.path(work, "results"))
for (f in rds_files) file.symlink(normalizePath(f), file.path(work, "data", "rds", basename(f)))
if (!is.na(diet) && file.exists(diet)) {
  for (n in c(diet_name, "ccbr951_tscan_so.rds")) {
    link <- file.path(work, "data", "rds", n)
    unlink(link)
    file.symlink(normalizePath(diet), link)
  }
}

# Child sessions inherit this session's library paths (e.g. an activated renv library)
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
rscript <- file.path(R.home("bin"), "Rscript")
continue_on_error <- Sys.getenv("CCBR951_CONTINUE_ON_ERROR") == "1"

cat("CCBR951 workflow\n  code:    ", root, "\n  results: ", results,
    "\n  inputs:  ", inputs,
    "\n  RDS:     ", if (is.na(diet)) "(not needed)" else diet,
    "\n  stages:  ", paste(stages, collapse = ", "), "\n\n", sep = "")

summary <- data.frame(stage = stages, status = NA_character_, minutes = NA_real_)
old_wd <- setwd(work)
for (i in seq_along(stages)) {
  s <- stages[i]
  stem <- sub("\\.R$", "", s)
  log <- file.path(results, "logs", paste0(stem, ".log"))
  expr <- sprintf("source('scripts/%s'); writeLines(capture.output(sessionInfo()), 'results/logs/%s_sessionInfo.txt')", s, stem)
  cmd <- sprintf("set -o pipefail; %s -e %s 2>&1 | tee %s", shQuote(rscript), shQuote(expr), shQuote(log))
  cat("==> ", s, "\n", sep = "")
  t0 <- Sys.time()
  rc <- system2("bash", c("-c", shQuote(cmd)))
  summary$minutes[i] <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
  summary$status[i] <- if (rc == 0) "ok" else paste0("failed (exit ", rc, ")")
  cat("<== ", s, ": ", summary$status[i], " in ", summary$minutes[i], " min\n\n", sep = "")
  if (rc != 0 && !continue_on_error) break
}
setwd(old_wd)
unlink(work, recursive = TRUE)

summary$status[is.na(summary$status)] <- "not run"
write.table(summary, file.path(results, "logs", "run_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(summary, row.names = FALSE)
if (any(summary$status != "ok")) quit(status = 1)
