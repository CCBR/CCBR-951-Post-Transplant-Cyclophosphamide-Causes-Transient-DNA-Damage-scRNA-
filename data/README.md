# Data

## `rds/` (not tracked)

Seurat objects are too large for git. Place (or symlink) them here before running the scripts:

| File | Used by | Original location |
|---|---|---|
| `ccbr951_whole.rds` | `01_pseudobulk.R` | `/Users/bianjh/Documents/Projects/Kanakry/CCBR_951/Data_Folder_copy/Miscellaneous/` |
| `ccbr951_reseq_azimuth.rds` | `05_clonotype_diversity.R` | `/rstudio-files/ccbr-data/users/Jing/CCBR_951/ccbr951_data/` |
| `ccbr951_tscan_so.rds` | `06`, `07`, `08` | `/vf/users/bianjh/ccbr951/ccbr951_for_DrCam/ccbr951_tscan_so.rds` |
| `ccbr951_tscan_so_diet.rds` (**use this**) | `06`, `07`, `09` (loaded as `ccbr951_tscan_so.rds`) | DietSeurat copy of the above; see below |

**The scRNA-seq scripts use the diet TSCAN object.** Place `ccbr951_tscan_so_diet.rds`
in `rds/`, then link it to the filename the scripts read:

```sh
ln -s ccbr951_tscan_so_diet.rds data/rds/ccbr951_tscan_so.rds
```

In a Code Ocean capsule, upload only the diet file as the data asset and link it
the same way (or attach it under the expected name). The full 7.0 GB original is
kept only as the archival source.

### Smaller TSCAN object for Code Ocean

`rds/ccbr951_tscan_so_diet.rds` is an untracked, gzip-compressed DietSeurat
copy: **3,890,526,039 bytes (3.89 decimal GB)**, reduced from 7,436,296,766
bytes. The original file is unchanged. SHA-256:
`01671291928138365bca43f0ef91149336f65a2489f07e139f5167d2407c801a`.

The copy was created with Seurat 5.6.0 using:

```r
slim <- DietSeurat(
  so,
  assays = c("RNA", "SCT"),
  layers = list(
    RNA = c("counts", "data"),
    SCT = c("counts", "data", "scale.data")
  ),
  dimreducs = c("pca", "umap", "tsne"),
  graphs = NULL,
  misc = TRUE
)
saveRDS(slim, "ccbr951_tscan_so_diet.rds", compress = "gzip")
```

RNA scaled values, the Protein assay, and neighbor graphs were removed.
All 24,779 cells, metadata, active identities, retained assay layers, and
PCA/UMAP/t-SNE reductions were checked for exact equality to the original.
The saved RDS was reloaded successfully. SCT scaled values are retained
because dual labeling reads them directly.

Compatibility checks (2026-12-10; script inputs have not been changed):

- `01` / `02`: cannot substitute this object for `ccbr951_whole.rds`.
  All `Vb13_Va8_5` values are FALSE, leaving zero cells for script `01`.
- `03a`-`04c`: use CSV inputs, not Seurat objects.
- `05`: cannot substitute for `ccbr951_reseq_azimuth.rds`; `cell_interest`,
  `Likely_CellType`, `cell_TRBV`, `cell_TRAV`, and `cell_TRAJ` are absent.
- `06`: runs with the diet object (TSCAN 1.50.0, about 2 minutes) after fixes now in
  the script: empty `MS_Celltype` levels (`Monocyte`, `unknown`) are dropped
  (otherwise `quickPseudotime` fails with "adjacency matrix contains NAs", also with
  the original RDS); the plot of the never-assigned `pseudo.all` is commented out;
  `legend.title = element_text("colour_by")` (an invalid font family under the PDF
  device) is now `element_text()`; and the top-level `return(NULL)` was removed.
- `07`: ran unmodified (apart from the RDS path) with the diet object:
  412 cytotoxic Day21-PTCy cells; wrote `Cytotoxic_DL_Cd4_Cd8a.pdf` and
  `Cytotoxic_DL_Cd4_Cd8a_metadata.csv`. The regenerated CSV has the same
  cells and `Classification` values as `inputs/Cytotoxic_DL_Cd4_Cd8a_metadata.csv`.
- `08`: not used.
- `09`: ran with the diet object after `MS_Celltype_1` was built using only
  the cell-type mapping logic from `08` (no TSCAN). All 24,779 cells were
  assigned, every cell type has a colour, and proportions sum to one at
  each timepoint. Note that `09` still sources `08` when `MS_Celltype_1` is
  missing, so it should be decoupled from `08` before use in a capsule.

To use the copy, explicitly select it at the scripts' RDS load step (or map
it to the expected filename in a capsule). The smaller file does not supply
the missing cell populations or metadata needed by `01` and `05`, and is
not suitable for protein analysis or reusing removed graphs.

## `inputs/` (tracked)

Precomputed tables. Scripts read these so later steps can run without rerunning earlier ones;
regenerated versions are written to `results/tables/`.

| File | Origin | Used by |
|---|---|---|
| `T4c_dlmeta.csv` (was `T4c dlmeta.csv`) | supplied input | `02_limma_T4C.R` |
| `T4C_limma_DEG_results.csv` | `02_limma_T4C.R` | `03a`, `03b` |
| `Vb6_limma_DEG_results.csv` (was `Vb6 limma (1).csv`) | supplied input | `03c`, `04a`–`04c` |
| `irrelevant_paths.csv` (was `Irrelevant paths.csv`) | unknown | `04a`–`04c` |
| `l2p_multi_80_sigpaths.csv` | supplied input | `04a`–`04c` |
| `ccbr951_tscan_so_metadata.csv` | metadata exported from `ccbr951_tscan_so.rds` | standalone metadata snapshot |
| `vb6_dl_meta.csv` | unknown (identical to the former `ccbr951_vb6_meta.csv`) | `06_tscan.R` |
| `Cytotoxic_DL_Cd4_Cd8a_metadata.csv` | `07_dual_label.R` | `08_pseudotime_cytotoxic.R` |
| `ccbr951_whole_ms_meta_redone.csv` | unknown | `07` (commented out) |
| `ccbr951_4c_meta.csv` | unknown | not referenced |
| `ccbr951_DEG_significant_LT21_LC21_20260811.csv` | unknown | not referenced |
| `ccbr951_DEG_significant_LT7_LT21_20260811.csv` | unknown | not referenced |
| `limma_Treg_vs_nonTreg_results.csv` | likely `archive/limma_working.R` | not referenced |

## Seurat metadata snapshot

Regenerate the metadata-only CSV from the repository root:

```sh
Rscript scripts/export_tscan_metadata.R /path/to/ccbr951_tscan_so.rds
```

The first CSV column contains the original cell barcodes (row names).
Read it in R with `read.csv("data/inputs/ccbr951_tscan_so_metadata.csv",
row.names = 1, check.names = FALSE)`. CSV preserves tabular values but not
R-specific types such as factor levels. The snapshot does not contain expression
matrices, embeddings, or other Seurat slots, so it cannot replace the RDS for
expression-based analyses or pseudotime inference.
