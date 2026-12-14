library(here)
library(SeuratObject)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript scripts/export_tscan_metadata.R /path/to/ccbr951_tscan_so.rds")
}

so <- readRDS(args[[1]])
if (!inherits(so, "Seurat")) {
  stop("The input must be a Seurat object.")
}
metadata <- so[[]]
if (!identical(rownames(metadata), colnames(so))) {
  stop("Metadata row names do not match the Seurat cell barcodes.")
}

output <- here::here("data", "inputs", "ccbr951_tscan_so_metadata.csv")
write.csv(metadata, output, row.names = TRUE)
exported <- read.csv(output, row.names = 1, check.names = FALSE)
if (!identical(dim(exported), dim(metadata)) ||
    !identical(rownames(exported), rownames(metadata)) ||
    !identical(colnames(exported), colnames(metadata))) {
  stop("Export validation failed: metadata dimensions or names changed.")
}
message("Saved ", nrow(metadata), " cells and ", ncol(metadata),
        " metadata columns to ", output)
