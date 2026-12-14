# CCBR951 scRNA-seq analysis

Analysis code for CCBR951 (PTCy vs PBS; CD4/Treg, Vb6 and cytotoxic T-cell subsets).

## Layout

```
R/          shared helper functions
scripts/    analysis scripts, numbered in run order
archive/    exploratory/superseded scripts (paths not updated)
data/
  inputs/   precomputed tables (tracked)
  rds/      Seurat objects (not tracked; see data/README.md)
results/
  tables/   generated tables (not tracked)
  figures/  generated figures (not tracked)
```

## Running

Run the whole workflow with the master script (Code Ocean: **Set as file to run** on `run`):

```sh
./run                         # same as: Rscript run_all.R
CCBR951_STAGES=03a,07 ./run   # run selected stages only
```

[`run_all.R`](run_all.R) runs each stage in a fresh R session and stops at the first failure
(`CCBR951_CONTINUE_ON_ERROR=1` to keep going). It writes outputs to `results/` (`/results` on
Code Ocean) plus per-stage logs, `sessionInfo()` files and `run_summary.tsv` in `results/logs/`.
It finds `ccbr951_tscan_so_diet.rds` in `data/rds/`, in a Code Ocean data asset under `/data/<asset>/`,
or via `CCBR951_RDS`. Default stages: `03a`–`03c`, `04a`–`04c`, `06`, `07`.
`01`/`02` and `05` are disabled because the diet RDS lacks the cells/metadata they need;
`08` and `09` are not part of the workflow.

Input CSVs are read from `data/inputs/` beside the master script, falling back
to `/data/inputs` on Code Ocean if the repository input directory is absent.
For another data-asset layout, set `CCBR951_INPUTS` to the directory containing
the CSVs, for example `export CCBR951_INPUTS=/data/inputs` in the capsule's run
script before invoking `Rscript`. File names are case-sensitive, including
`T4C_limma_DEG_results.csv`. The temporary working directory printed by `here()`
contains links to these inputs; the files are not copied there.

Paths are resolved with [`here`](https://here.r-lib.org/) relative to the repository root, so scripts can be
run from any working directory inside the repo. Put the required `.rds` files in `data/rds/` first.
Scripts call `here::here()` explicitly because packages such as `plyr` export a
different `here()` function that can mask the path helper.

> **Note — TSCAN Seurat object:** the scRNA-seq scripts that read
> `ccbr951_tscan_so.rds` (`06`, `07`, `09`) use the **diet** copy,
> `ccbr951_tscan_so_diet.rds` (3.89 GB; under the 5 GB Code Ocean upload limit).
> The scripts load `data/rds/ccbr951_tscan_so.rds`, so point that name at the diet file:
>
> ```sh
> ln -s ccbr951_tscan_so_diet.rds data/rds/ccbr951_tscan_so.rds
> ```
>
> See [data/README.md](data/README.md#smaller-tscan-object-for-code-ocean) for how it was made and validated.

A metadata-only snapshot of `ccbr951_tscan_so.rds` is included in
`data/inputs/ccbr951_tscan_so_metadata.csv`. See [data/README.md](data/README.md)
for the source RDS location and the export command. This snapshot is not a
replacement for the full Seurat object.

The [preprocessing scripts](preprocessing/README.md) document upstream QC,
normalization, and TCR integration in NIDAP. The downstream workflow still
starts from processed inputs and does not run these scripts.

| Script | Inputs | Outputs (`results/`) |
|---|---|---|
| `01_pseudobulk.R` | `ccbr951_whole.rds` | `pseudobulk` object in the R session |
| `02_limma_T4C.R` | `pseudobulk` (sources 01 if missing), `T4c_dlmeta.csv` | `tables/T4C_limma_DEG_results.csv` |
| `03a_volcanoes_T4C.R` | `T4C_limma_DEG_results.csv` | `figures/volcanoes_T4C/` |
| `03b_volcanoes_Bulk_Results.R` | `T4C_limma_DEG_results.csv` | `figures/volcanoes_Bulk_Results/` |
| `03c_volcanoes_Vb6.R` | `Vb6_limma_DEG_results.csv` | `figures/volcanoes_Vb6/` |
| `04a_l2p_vb6.R` | `Vb6_limma_DEG_results.csv`, `irrelevant_paths.csv`, `l2p_multi_80_sigpaths.csv` | `figures/ccbr951_vb6_l2p.png` |
| `04b_l2p_vb6_all.R` | same as 04a | `figures/ccbr951_vb6_l2p_all.png` |
| `04c_l2p_vb6_all_pathways.R` | same as 04a | `figures/ccbr951_vb6_l2p_all_pathways.png` |
| `05_clonotype_diversity.R` | `ccbr951_reseq_azimuth.rds`, `R/lorenzCurve_mod.R` | `figures/lorenz_*_hi_res.png` |
| `06_tscan.R` | `ccbr951_tscan_so.rds`, `vb6_dl_meta.csv` | `figures/UMAP_*`, `figures/TSNE_celltype_hi_res.png` |
| `07_dual_label.R` | `ccbr951_tscan_so.rds` | `figures/Cytotoxic_DL_Cd4_Cd8a.pdf`, `tables/Cytotoxic_DL_Cd4_Cd8a_metadata.csv` |
| `08_pseudotime_cytotoxic.R` | `ccbr951_tscan_so.rds`, `Cytotoxic_DL_Cd4_Cd8a_metadata.csv` | `figures/TSNE_celltype_hi_res.pdf`, `figures/TSCAN_pseudotime_hi_res.pdf` |
| `09_celltype_proportions_barplot.R` | `so` with `MS_Celltype_1` (sources 08 if missing) | `figures/MS_Celltype_Proportions_Barplot.pdf` |

## Known caveats

- `03a` and `03b` both read the T4C limma results and differ only in plot styling.
- `05_clonotype_diversity.R` reads LymphoSeq's bundled example TCRB/IGH data via `system.file()`, not CCBR951 repertoire data.
- `04c` originally wrote to the same file name as `04b`; it now writes `ccbr951_vb6_l2p_all_pathways.png`.

## R environment

[`renv.lock`](renv.lock) pins the Biowulf environment the master workflow was verified with
(R 4.6.1, Bioconductor 3.23, including `l2p`/`l2psupp` 0.0-14 from
[CCBR/l2p](https://github.com/CCBR/l2p) at commit `ab389bc`). Restore it with:

```r
install.packages("renv")
renv::restore(lockfile = "renv.lock", prompt = FALSE)
```

### Code Ocean (R 4.5.1)

Select the R 4.5.1 starter image and use [`renv.codeocean.lock`](renv.codeocean.lock),
which targets R 4.5.1 and Bioconductor 3.22. Do not use the Biowulf lockfile in this
image; `renv` restores packages, not R itself.

Both lockfiles include TSCAN and the optional clonotype-analysis dependencies:
`LymphoSeq`, `LymphoSeqDB`, `ineq`, and their transitive dependencies (including
`ggtree` and `msa`). Installing these does not enable script `05` or supply its
missing cell annotations; it remains disabled in the default workflow.
After a lockfile update, replace the copy in the capsule's environment build
context and rebuild the environment.

The build-time postInstall script cannot access `/code` or `/data`.
Include `renv.codeocean.lock` in the capsule's **environment build context** and
add these lines to the Dockerfile before the existing `RUN /postInstall`.
The Ubuntu 22.04 image needs the GLPK and WebP runtime libraries for `igraph`
and `ragg`:

```dockerfile
RUN apt-get update && apt-get install -y --no-install-recommends libglpk40 libwebpmux3
COPY renv.codeocean.lock /opt/ccbr951/renv.lock
```

In postInstall, restore into the image's site library so fresh R sessions can
find the packages without activating a project-specific library:

```sh
#!/usr/bin/env bash
set -euo pipefail
export RENV_CONFIG_CACHE_ENABLED=FALSE
Rscript --vanilla -e '
if (getRversion() != "4.5.1") stop("Use the Code Ocean R 4.5.1 starter image.")
install.packages("renv", repos = "https://cloud.r-project.org")
options(renv.http.useragent = paste0("R/", getRversion(), " ", getOption("HTTPUserAgent")))
renv::restore(project = "/opt/ccbr951", lockfile = "/opt/ccbr951/renv.lock",
              library = .libPaths()[1], prompt = FALSE)
'
```

Keep the environment copy of the lockfile synchronized with the repository copy.
Custom Dockerfile editing may disable Code Ocean's graphical environment editor;
coordinate with the capsule administrator if needed. The lockfile was clean-restored
and all eight workflow stages passed locally using the same Code Ocean starter image
via Apptainer. The managed capsule build still needs to be verified in Code Ocean.

Regenerate each lockfile from its matching R and package environment. Run
`Rscript scripts/snapshot_renv.R` for Biowulf, or
`RENV_PATHS_LOCKFILE=renv.codeocean.lock Rscript scripts/snapshot_renv.R`
for Code Ocean.

## R packages

Seurat, dplyr, ggplot2, ggrepel, ggExtra, EnhancedVolcano, limma, edgeR, sva, scran, scater, TSCAN, mclust,
LymphoSeq, ineq, l2p, l2psupp, here, plus tidyverse helpers (tidyr, tibble, stringr, magrittr, plyr, reshape2,
gridExtra, gtable, scales, RCurl).
