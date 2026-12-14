library(here)

library(Seurat)
library(dplyr)
mem.maxVSize(vsize = 60000)
so <- readRDS(here::here("data", "rds", "ccbr951_tscan_so_diet.rds"))
so <- subset(so, cells = colnames(so)[so$Vb13_Va8_5 == "TRUE"])

pseudobulk <- as.data.frame.matrix(AverageExpression(so, assays = "SCT",
                                                     return.seurat = FALSE,
                                                     group.by = c("orig.ident","Foxp3_Cd25"),
                                                     slot = "data")[[1]])

pseudobulk$Gene <- rownames(pseudobulk)
pseudobulk <- pseudobulk %>% select("Gene", everything())
rownames(pseudobulk) <- NULL
