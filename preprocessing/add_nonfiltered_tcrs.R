suppressMessages(library(Seurat))
suppressMessages(library(ggplot2))
suppressMessages(library(gtable))
suppressMessages(library(gridExtra))
suppressMessages(library(reshape2))
suppressMessages(library(RColorBrewer))
suppressMessages(library(dplyr))
legend_position = "top"

Seurat_Object <- troubleshooting_combine_renormalize_nonfiltered
object.class <- getClass(class(Seurat_Object))
azm <- ccbr951_CD4_subtype_meta

if(object.class@className == "RFoundryObject") {
  cat("1. Reading Seurat Object from dataset: RObjectdata.rds\n\n")
  
  so = Seurat_Object$value
} else {
  cat("1. Reading Seurat Object from dataset: seurat_object.rds\n\n")
  
  fs <- Seurat_Object$fileSystem()
  path <- fs$get_path("seurat_object.rds", 'r')
  so <- readRDS(path)
}

so@meta.data$Barcode <- rownames(so@meta.data)
metadata <- SparkR::collect(TCR_results_testing)

#implement a check for identical Barcodes
if ("integrated" %in% names(so@assays)) {
  print("Batch-corrected data detected. Appending sample names to Barcode in so@meta.data$Barcode...")
  so@meta.data$Barcode <- paste0(so@meta.data$sample_name,'_', gsub('.{2}$', '', so@meta.data$Barcode))
  rownames(so@meta.data) <- so@meta.data$Barcode
  if (length(intersect(rownames(so@meta.data), metadata$Barcode)) == 0) {
    print("Warning: Cell barcodes do not match between batch corrected RNA data and TCR data.")
  }
  so <- RenameCells(object = so, old.names = colnames(so), new.names = (so@meta.data$Barcode))
}

rownames(metadata) <-metadata$Barcode #has a barcode column
merged.metadata <- merge(so@meta.data,metadata, by="Barcode",all.x=TRUE) %>% replace(., is.na(.), "Not captured")
rownames(merged.metadata) <- merged.metadata$Barcode
so@meta.data <- merged.metadata

so@meta.data$cd4_subtype <- azm$predictedclass[match(so$Barcode,azm$Barcode)]
so@meta.data$conf_score <- azm$predictedclassscore[match(so$Barcode,azm$Barcode)]

output <- new.output()
output_fs <- output$fileSystem()
saveRDS(so, output_fs$get_path("seurat_object.rds", 'w'))