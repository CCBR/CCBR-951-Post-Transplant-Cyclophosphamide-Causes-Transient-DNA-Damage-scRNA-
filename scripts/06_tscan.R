library(here)

## Basic Parameters:
SelectedColumnName <- "MS_Celltype"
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
meta <- read.csv(here::here("data", "inputs", "vb6_dl_meta.csv"))

## Workaround Dots and Underscores
RealMetadata <- so@meta.data
#LABEL <- colnames(RealMetadata[match(SelectedColumnName,names(UserFacing_MetaData))-1])
LABEL <- SelectedColumnName

## Cleaning a gene List
GeneList <- rownames(so@assays$RNA@counts)
print("The following genes were used:")
print(intersect(custom_gene_list, GeneList)) 

print("The following genes were not found:")
print(setdiff(custom_gene_list, GeneList))

custom_gene_list <- intersect(custom_gene_list, GeneList)

## Part I: Trajectory - constructing trajectory path

# Empty factor levels (e.g. Monocyte, unknown) make TSCAN's MST adjacency matrix contain NAs
so@meta.data[[LABEL]] <- droplevels(as.factor(so@meta.data[[LABEL]]))

Idents(so) <- LABEL
dimplot <- DimPlot(so)
sce <- as.SingleCellExperiment(so)
colLabels(sce) <- colData(sce)[[LABEL]] 

by.cluster <- aggregateAcrossCells(sce, ids=colLabels(sce))
centroids <- reducedDim(by.cluster, "PCA")

# Set clusters=NULL as we have already aggregated above.
mst <- TSCAN::createClusterMST(centroids, clusters=NULL)

line.data <- reportEdges(by.cluster, mst=mst, clusters=NULL, use.dimred="TSNE")
plot_tsne1 <- plotTSNE(sce, colour_by="label") + geom_line(data=line.data, mapping=aes(x=tSNE_1, y=tSNE_2, group=edge))

# Lets also try UMAP:
line.data.umap <- reportEdges(by.cluster, mst=mst, clusters=NULL, use.dimred="UMAP")
plot_umap1 <- plotUMAP(sce, colour_by="label") + geom_line(data=line.data.umap, mapping=aes(x=UMAP_1, y=UMAP_2, group=edge)) + theme(text = element_text(size = 30), axis.text = element_text(size = 30), legend.position = "right")

print(plot_umap1)

# custom_colors_trt <- c(
#   "Day0"        = "#a77aea",  # dark green
#   "Day3"        = "#489548",  # deep orange
#   "Day7-PBS"    = "#4eafbe",  # purplish blue
#   "Day7-PTCy"   = "#a8e255",  # magenta
#   "Day21-PBS"   = "#eea6d6",  # olive green
#   "Day21-PTCy"  = "#824572"   # brown
# )

custom_colors_trt <- c(
  "Day0"        ="#BAE5DD",  # mint / aqua
  "Day3"        = "#FFFFD1",  # pale yellow
  "Day7-PBS"    = "#D8D6E9",  # lavender
  "Day7-PTCy"   = "#FDB3AA",  # salmon / coral
  "Day21-PBS"   = "#B3D0E5",  # light blue
  "Day21-PTCy"  = "#FED2A1"   # peach / orange
)

plot_umap1_trt <- plotUMAP(sce, colour_by = "Treatment_Timepoint") + 
  geom_line(data = line.data.umap, mapping = aes(x = UMAP_1, y = UMAP_2, group = edge)) +
  theme_classic() +
  theme(
    text = element_text(size = 30),
    axis.text = element_text(size = 30),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right",
    legend.key.size = unit(1.5, "lines"),
    legend.text = element_text(size = 13),
    legend.title = element_text()
  ) + 
  guides(color = guide_legend(override.aes = list(size = 10))) +
  scale_color_manual(values = custom_colors_trt)

ggsave(here::here("results", "figures", "UMAP_trt_hi_res.png"), plot_umap1_trt, width = 12, height = 10, dpi = 800)

print(plot_umap1_trt)

# Define your custom colors
custom_colors_celltype <- rev(c("Cytotoxic" = "#80B1D3", "Chemokine" = "#FB8072", "T-helper" = "#BEBADA", "Activated" = "#FFFFB3", "Naive" = "#8DD3C7"))

# Assuming `sce` is your SingleCellExperiment object
plot_umap1_celltype <- plotUMAP(sce, colour_by = "MS_Celltype") + 
  geom_line(data = line.data.umap, mapping = aes(x = UMAP_1, y = UMAP_2, group = edge)) +
  theme_classic() +
  theme(
    text = element_text(size = 30),
    axis.text = element_text(size = 30),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right",
    legend.key.size = unit(1.5, "lines"),
    legend.text = element_text(size = 13)
  ) + 
  guides(color = guide_legend(override.aes = list(size = 10))) +
  scale_color_manual(values = custom_colors_celltype)

ggsave(here::here("results", "figures", "UMAP_celltype_hi_res.png"), plot_umap1_celltype, width = 12, height = 10, dpi = 800)

plot_tsne1_celltype <- plotTSNE(sce, colour_by = "MS_Celltype") + 
  geom_line(data = line.data, mapping = aes(x = tSNE_1, y = tSNE_2, group = edge)) +
  theme_classic() +
  theme(
    text = element_text(size = 30),
    axis.text = element_text(size = 30),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right",
    legend.key.size = unit(1.5, "lines"),
    legend.text = element_text(size = 13)
  ) + 
  guides(color = guide_legend(override.aes = list(size = 10))) +
  scale_color_manual(values = custom_colors_celltype)

ggsave(here::here("results", "figures", "TSNE_celltype_hi_res.png"), plot_tsne1_celltype, width = 12, height = 10, dpi = 800)


#plot_umap1_timepoint <- plotUMAP(sce, colour_by="Timepoint") + geom_line(data=line.data.umap, mapping=aes(x=UMAP_1, y=UMAP_2, group=edge)) + theme(text = element_text#(size = 10), axis.text = element_text(size = 15))

#plot_umap1_trt_time <- plotUMAP(sce, colour_by="Treatment_Timepoint") + geom_line(data=line.data.umap, mapping=aes(x=UMAP_1, y=UMAP_2, group=edge)) + theme(text = element_text(size = 10), axis.text = element_text(size = 15))

map.tscan <- mapCellsToEdges(sce, mst=mst, use.dimred="PCA")
tscan.pseudo <- orderCells(map.tscan, mst)
##head(tscan.pseudo)

common.pseudo <- averagePseudotime(tscan.pseudo) 

plot_tsne2 <- plotTSNE(sce, colour_by=I(common.pseudo), 
                       text_by="label", text_colour="red") +
  geom_line(data=line.data, mapping=aes(x=tSNE_1, y=tSNE_2, group=edge)) +
  ggtitle("TSCAN-based MST")

plot_umap2 <- plotUMAP(sce, colour_by=I(common.pseudo), 
                       text_by="label", text_colour="red") +
  geom_line(data=line.data.umap, mapping=aes(x=UMAP_1, y=UMAP_2, group=edge)) +
  ggtitle("TSCAN-based MST")


## Part II: Pseudotime

# pseudo.all <- TSCAN::quickPseudotime(sce, use.dimred="PCA", start = "Naive")
#head(pseudo.all$ordering)


pseudo.mnn <- TSCAN::quickPseudotime(sce, use.dimred="PCA", with.mnn=TRUE, start = "Naive")
mnn.pseudo <- averagePseudotime(pseudo.mnn$ordering)
plot_tsne3 <- plotTSNE(sce, colour_by=I(mnn.pseudo), text_by="label", text_colour="red") +
  geom_line(data=pseudo.mnn$connected$TSNE, mapping=aes(x=tSNE_1, y=tSNE_2, group=edge)) +
  ggtitle("TSCAN with MNN distances-based MST") + theme(text = element_text(size = 10),
                                                        axis.text = element_text(size = 15))
plot_umap3 <- plotUMAP(sce, colour_by=I(mnn.pseudo), text_by="label", text_colour="red") +
  geom_line(data=pseudo.mnn$connected$UMAP, mapping=aes(x=UMAP_1, y=UMAP_2, group=edge)) +
  ggtitle("TSCAN with MNN distances-based MST") + theme(text = element_text(size = 10),
                                                        axis.text = element_text(size = 15))


## Part III
### From Chapter 10.3.2, Changes along a trajectory
sce$Pseudotime <- pathStat(tscan.pseudo)[,1]
#sce$TSCAN.first <- pathStat(tscan.pseudo)[,1]
#sce$TSCAN.second <- pathStat(tscan.pseudo)[,2]
pseudo <- TSCAN::testPseudotime(sce, pseudotime=tscan.pseudo[,1])[[1]]
sorted <- pseudo[order(pseudo$p.value),]

up.left <- sorted[sorted$logFC < 0,]
up.left$SYMBOL <- rownames(up.left)
best <- head(up.left$SYMBOL, 10)

# spike in genes of interest if missing
TopDecrease <- plotExpression(sce, features=unique(c(best,"Junb","H2-K1","H2-D1","B2m","Il2rg","Icos")), x="Pseudotime", colour_by="label", ncol = 5) + ggtitle("Expression of the top 10 genes that decrease in expression with increasing pseudotime")

up.right <- sorted[sorted$logFC > 0,]
up.right$SYMBOL <- rownames(up.right)
best <- head(up.right$SYMBOL, 10)

TopIncrease <- plotExpression(sce, features=unique(c(best,"Ccl4", "Ccl5", "Gzmb", "Gzma","Prf1")), x="Pseudotime", colour_by="label", ncol = 5) + ggtitle("Expression of the top 10 genes that increase in expression with increasing pseudotime")


on.first.path <- !is.na(sce$Pseudotime)


## Printing Pretty Pics:
print(dimplot)

set.seed(1)
# pseudo.all is commented out in Part II
# plot(pseudo.all$mst)

print(plot_tsne1)
grid.arrange(plot_tsne2, plot_tsne3, ncol = 2)

print(plot_umap1)
print(plot_umap1_trt)
#print(plot_umap1_timepoint)
#print(plot_umap1_trt_time)
grid.arrange(plot_umap2, plot_umap3, ncol = 2)

# spike in genes of interest if missing
plot(TopDecrease)
plot(TopIncrease)
plotHeatmap(sce[,on.first.path], order_columns_by="Pseudotime", colour_columns_by="label", features=unique(c(head(up.right$SYMBOL, 50),"Ccl4", "Ccl5", "Gzmb", "Gzma","Prf1")), center=TRUE, main="Expression of the top 50 genes that increase in expression with increasing pseudotime")
plotHeatmap(sce[,on.first.path], order_columns_by="Pseudotime", colour_columns_by="label", features=unique(c(head(up.left$SYMBOL, 50),"Junb","H2-K1","H2-D1","B2m","Il2rg","Icos")), center=TRUE, main="Expression of the top 50 genes that decrease in expression with increasing pseudotime")


if(length(custom_gene_list) > 0)
{
  CustomScatter <- plotExpression(sce, features=custom_gene_list, x="Pseudotime", colour_by="label", ncol = 5) + 
    ggtitle("Expression of genes with increasing pseudotime")
  plot(CustomScatter)
  
  plotHeatmap(sce[,on.first.path],
              order_columns_by="Pseudotime",
              colour_columns_by="label",
              features=custom_gene_list,
              center=TRUE,
              main="Expression of genes with increasing pseudotime")
}
