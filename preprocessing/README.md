# Upstream preprocessing (NIDAP)

These are unchanged copies of the original NIDAP workbook scripts, retained
to document how the data was processed. They are not standalone `Rscript`
entry points: NIDAP supplies workbook inputs and output handles, and the TCR
steps use SparkR-backed inputs or outputs. No raw files are included.

| Script | Workbook input | What it produces |
|---|---|---|
| [process_raw.R](process_raw.R) | `CCBR_951_Data` (10x `.h5` files) | Per-sample Seurat objects and initial QC plots |
| [pca_norm.R](pca_norm.R) | `Postfilter_QC_Plots_nonfiltered` (Seurat RDS) | A list of Seurat objects with normalization and PCA, plus diagnostic plots |
| [combine_norm.R](combine_norm.R) | `ccbr951_pca_norm` | Merged, normalized Seurat object and diagnostic plots |
| [low_count_clones.R](low_count_clones.R) | `CCBR_951_w_TCR` (10x filtered contig annotations) | Cell-level TCR annotations and clonotype assignments |
| [add_nonfiltered_tcrs.R](add_nonfiltered_tcrs.R) | `troubleshooting_combine_renormalize_nonfiltered`, `TCR_results_testing`, and `ccbr951_CD4_subtype_meta` | Seurat object with TCR and CD4 subtype metadata |

The workbook bindings show that PCA/normalization precedes the combine step.
The files do not establish every intermediate connection or how these outputs
became `ccbr951_tscan_so.rds`. The downstream workflow, including a future
Code Ocean capsule, can continue to use processed inputs without running
these NIDAP steps.

The original [combine_norm.R](combine_norm.R#L68) fails a standalone R parse
because `else` starts on a new line. It is preserved unchanged here.
