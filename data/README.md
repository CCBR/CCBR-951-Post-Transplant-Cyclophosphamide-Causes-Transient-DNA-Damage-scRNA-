# Data

## `rds/` (not tracked)

Seurat objects are too large for git. Place (or symlink) them here before running the scripts:

| File | Used by | Original location |
|---|---|---|
| `ccbr951_whole.rds` | `01_pseudobulk.R` | `/Users/bianjh/Documents/Projects/Kanakry/CCBR_951/Data_Folder_copy/Miscellaneous/` |
| `ccbr951_reseq_azimuth.rds` | `05_clonotype_diversity.R` | `/rstudio-files/ccbr-data/users/Jing/CCBR_951/ccbr951_data/` |
| `ccbr951_tscan_so.rds` | `06`, `07`, `08` | unknown |

## `inputs/` (tracked)

Precomputed tables. Scripts read these so later steps can run without rerunning earlier ones;
regenerated versions are written to `results/tables/`.

| File | Origin | Used by |
|---|---|---|
| `T4c_dlmeta.csv` (was `T4c dlmeta.csv`) | unknown | `02_limma_T4C.R` |
| `T4C_limma_DEG_results.csv` | `02_limma_T4C.R` | `03a`, `03b` |
| `Vb6_limma_DEG_results.csv` (was `Vb6 limma (1).csv`) | unknown | `03c`, `04a`–`04c` |
| `irrelevant_paths.csv` (was `Irrelevant paths.csv`) | unknown | `04a`–`04c` |
| `l2p_multi_80_sigpaths.csv` | unknown | `04a`–`04c` |
| `vb6_dl_meta.csv` | unknown (identical to the former `ccbr951_vb6_meta.csv`) | `06_tscan.R` |
| `Cytotoxic_DL_Cd4_Cd8a_metadata.csv` | `07_dual_label.R` | `08_pseudotime_cytotoxic.R` |
| `ccbr951_whole_ms_meta_redone.csv` | unknown | `07` (commented out) |
| `ccbr951_4c_meta.csv` | unknown | not referenced |
| `ccbr951_DEG_significant_LT21_LC21_20260811.csv` | unknown | not referenced |
| `ccbr951_DEG_significant_LT7_LT21_20260811.csv` | unknown | not referenced |
| `limma_Treg_vs_nonTreg_results.csv` | likely `archive/limma_working.R` | not referenced |
