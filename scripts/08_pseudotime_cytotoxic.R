library(here)
SelectedColumnName <- "MS_Celltype_1"
custom_gene_list <- ""

mem.maxVSize(vsize = 60000)

## --------- ##
## Libraries ##
## --------- ##
library(Seurat)
library(ggplot2)
library(grid)
library(gridExtra)

library(scran)
library(scater)
library(TSCAN)
library(mclust)
#library(igraph)

## Modifying Custom Gene List:
## Replace commas with spaces and split the string
split_values <- unlist(strsplit(gsub(",", " ", custom_gene_list), " "))
custom_gene_list <- split_values[split_values != ""]

## Input SO.
cat("Reading Seurat Object from dataset: seurat_object.rds\n\n")

so <- readRDS(here::here("data", "rds", "ccbr951_tscan_so.rds"))
meta_to_append <- read.csv(here::here("data", "inputs", "Cytotoxic_DL_Cd4_Cd8a_metadata.csv"), row.names = 1)

## Workaround Dots and Underscores
RealMetadata <- so@meta.data
#LABEL <- colnames(RealMetadata[match(SelectedColumnName,names(UserFacing_MetaData))-1])
LABEL <- SelectedColumnName

## Create MS_Celltype_1 column combining MS_Celltype with dual-label classification
library(dplyr)

# Initialize the new column as character to avoid factor level issues
so@meta.data$MS_Celltype_1 <- as.character(so@meta.data$MS_Celltype)

# Get cell barcodes that match between so and meta_to_append
matching_cells <- intersect(rownames(so@meta.data), rownames(meta_to_append))

cat("Processing", length(matching_cells), "matching cells\n")

# Create a lookup table from meta_to_append
classification_lookup <- meta_to_append[matching_cells, "Classification", drop = FALSE]
classification_lookup$Classification <- as.character(classification_lookup$Classification)

# Track cells to remove (double negatives)
cells_to_remove <- c()

# For matching cells, update classification based on dual-label
for (cell in matching_cells) {
  if (so@meta.data[cell, "MS_Celltype"] == "Cytotoxic") {
    classification <- as.character(classification_lookup[cell, "Classification"])
    
    # Map classification to detailed cytotoxic subtype
    if (classification == "Cd4+") {
      so@meta.data[cell, "MS_Celltype_1"] <- "Cytotoxic_Cd4_pos"
    } else if (classification == "Cd8a+") {
      so@meta.data[cell, "MS_Celltype_1"] <- "Cytotoxic_Cd8_pos"
    } else if (classification == "Cd4+/Cd8a+") {
      so@meta.data[cell, "MS_Celltype_1"] <- "Cytotoxic_Double_pos"
    } else if (classification == "Cd4-/Cd8a-") {
      # shouldn't be any double negatives since Cd4+ cells were flow sorted, keep as as Cytotoxic_Cd4_pos
      so@meta.data[cell, "MS_Celltype_1"] <- "Cytotoxic_Cd4_pos"
    }
  }
}

# For unclassified cytotoxic cells (not in meta_to_append), assign default classification
unclassified_cyto <- so@meta.data$MS_Celltype_1 == "Cytotoxic"
so@meta.data[unclassified_cyto, "MS_Celltype_1"] <- "Cytotoxic_Cd4_pos"

# Remove cells with double negative classification
cat("Total cells before filtering:", ncol(so), "\n")
cat("Cells removed (double negative cytotoxic):", length(cells_to_remove), "\n")
so <- subset(so, cells = setdiff(colnames(so), cells_to_remove))
cat("Total cells after filtering:", ncol(so), "\n")
cat("\nFinal MS_Celltype_1 distribution:\n")
print(table(so@meta.data$MS_Celltype_1))
cat("Total cells after filtering:", ncol(so), "\n")

## Cleaning a gene List
GeneList <- rownames(so@assays$RNA@counts)
print("The following genes were used:")
print(intersect(custom_gene_list, GeneList)) 

print("The following genes were not found:")
print(setdiff(custom_gene_list, GeneList))

custom_gene_list <- intersect(custom_gene_list, GeneList)

## Part I: Trajectory - constructing trajectory path

Idents(so) <- LABEL
dimplot <- DimPlot(so)
sce <- as.SingleCellExperiment(so)
colLabels(sce) <- colData(sce)[[LABEL]] 

by.cluster <- aggregateAcrossCells(sce, ids=colLabels(sce))
centroids <- reducedDim(by.cluster, "PCA")

# Set clusters=NULL as we have already aggregated above.
mst <- TSCAN::createClusterMST(centroids, clusters=NULL)

line.data <- reportEdges(by.cluster, mst=mst, clusters=NULL, use.dimred="TSNE")

# Lets also try UMAP:
line.data.umap <- reportEdges(by.cluster, mst=mst, clusters=NULL, use.dimred="UMAP")

custom_colors <- c(
  "Naive"                 = "#BAE5DD",  # mint / aqua
  "Activated"             = "#FFFFD1",  # pale yellow
  "T-helper"              = "#D8D6E9",  # lavender
  "Chemokine"             = "#FDB3AA",  # salmon / coral
  "Cytotoxic_Cd4_pos"     = "#4A90E2",  # bright blue
  "Cytotoxic_Cd8_pos"     = "#F39C12",  # bright orange
  "Cytotoxic_Double_pos"  = "#E74C3C"   # bright red
)

# Set factor levels to control legend order
celltype_order <- c("Naive", "Activated", "T-helper", "Chemokine", 
                    "Cytotoxic_Cd4_pos", "Cytotoxic_Cd8_pos", "Cytotoxic_Double_pos")
sce$MS_Celltype_1 <- factor(sce$MS_Celltype_1, levels = celltype_order)

plot_tsne1_celltype <- plotTSNE(sce, colour_by = "MS_Celltype_1") + 
  geom_line(data = line.data, mapping = aes(x = tSNE_1, y = tSNE_2, group = edge)) +
  theme_classic() +
  theme(
    text = element_text(size = 15),
    axis.text = element_text(size = 15),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right",
    legend.key.size = unit(1.5, "lines"),
    legend.text = element_text(size = 15)
  ) + 
  guides(color = guide_legend(override.aes = list(size = 10))) +
  scale_color_manual(values = custom_colors)

# Save plot as PDF
ggsave(here::here("results", "figures", "TSNE_celltype_hi_res.pdf"), plot_tsne1_celltype, width = 8, height = 6)

pseudo.mnn <- TSCAN::quickPseudotime(sce, use.dimred="PCA", with.mnn=TRUE, start = "Naive")
mnn.pseudo <- averagePseudotime(pseudo.mnn$ordering)
plot_tsne3 <- plotTSNE(sce, colour_by=I(mnn.pseudo), text_by="label", text_colour="red",
                        text_size=5) +
  geom_line(data=pseudo.mnn$connected$TSNE, mapping=aes(x=tSNE_1, y=tSNE_2, group=edge),
            colour="orange", linewidth=1.2) +
  ggtitle("TSCAN with MNN distances-based MST") + theme(
    text = element_text(size = 15),
    axis.text = element_text(size = 15),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right",
    legend.key.size = unit(1.5, "lines"),
    legend.text = element_text(size = 15)
  )

# plotTSNE's text_by labels don't accept a fontface argument directly, so make
# the text layer bold by editing its aes_params after the fact.
text_layer_idx <- which(vapply(plot_tsne3$layers, function(l) {
  inherits(l$geom, "GeomText") || inherits(l$geom, "GeomTextRepel")
}, logical(1)))
for (idx in text_layer_idx) {
  plot_tsne3$layers[[idx]]$aes_params$fontface <- "bold"
}

# Reorder layers so the text label layer(s) are drawn last, on top of the
# trajectory line (ggplot draws layers in list order, last = topmost).
other_layer_idx <- setdiff(seq_along(plot_tsne3$layers), text_layer_idx)
plot_tsne3$layers <- plot_tsne3$layers[c(other_layer_idx, text_layer_idx)]

# Save pseudotime plot as PDF
ggsave(here::here("results", "figures", "TSCAN_pseudotime_hi_res.pdf"), plot_tsne3, width = 8, height = 6)
