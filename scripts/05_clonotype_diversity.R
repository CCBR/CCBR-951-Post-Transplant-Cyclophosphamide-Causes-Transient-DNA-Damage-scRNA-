library(here)
library(Seurat)
library(dplyr)
library(ggplot2)
### Shannon Diversity

# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("ggtree")
# BiocManager::install("LymphoSeq")

source(here::here("R", "lorenzCurve_mod.R"))

so <- readRDS(here::here("data", "rds", "ccbr951_tscan_so_diet.rds"))

Idents(so) <- so$cell_interest
Vb6 <- subset(so, idents = "Vb6")

Idents(Vb6) <- Vb6$MS_Celltype

library(LymphoSeq)
TCRB.path <- system.file("extdata", "TCRB_sequencing", package = "LymphoSeq")

# Returns a list, each data.frame within the list is a group of clonotype sequences (and corresponding information)
TCRB.list <- readImmunoSeq(path = TCRB.path)

# Color scheme for timepoints
custom_colors_trt <- c(
  "Day0"        = "#E2090E",  # red
  "Day3"        = "#FF7701",  # orange
  "Day7-PBS"    = "#DEC220",  # yellow
  "Day7-PTCy"   = "#DB728B",  # pink
  "Day21-PBS"   = "#30868B",  # teal
  "Day21-PTCy"  = "#76647C"   # purple
)

# Loop across cell types
cell_types <- c("CD4_T", "Treg")

for (cell_type in cell_types) {
  
  cat("\n========================================\n")
  cat("Processing:", cell_type, "\n")
  cat("========================================\n\n")
  
  # Subset to current cell type
  Vb6_subset <- subset(Vb6, idents = cell_type)
  
  # Using NIDAP Data in place of Immunoseq tsv
  meta <- Vb6_subset@meta.data
  meta$pooled_ident <- gsub(c("_rep1|_rep2"),"", meta$orig.ident)
  meta$pooled_ident <- gsub("_","-",meta$pooled_ident)
  meta$pooled_ident <- gsub("-no-treatment","",meta$pooled_ident)
  meta$pooled_ident <- factor(meta$pooled_ident, levels = c("Day0", "Day3", "Day7-PBS",
                                                            "Day7-PTCy", "Day21-PBS",
                                                            "Day21-PTCy"))
  
  # First remove rows with "Not captured" and "Other" and apply other filters
  so_meta <- meta[meta$clonotype_id != "Not captured",]
  so_meta <- so_meta[so_meta$clonotype_id != "Other",]
  so_meta <- so_meta[so_meta$cell_TRBV == "TRBV19",]
  
  table(so_meta$Treatment_Timepoint)
  
  TCRB.list.subset <- list()
  
  for (sample in unique(meta$pooled_ident)){
    meta_sub <- so_meta[so_meta$pooled_ident == sample,]
    
    test <- table(meta_sub$clonotype_id,meta_sub$cell_TRAV)
    test_bool <- as.matrix(test > 0)
    
    # verify whether there are clonotypes that correspond to multiple TRBV / TRAV regions
    verify <- test[rowSums(test_bool) > 1,]
    print(nrow(verify))
    
    # remove clonotype sequence(s) that correspond to multiple regions from meta
    meta_sub <- meta_sub[!meta_sub$clonotype_id %in% rownames(verify),]
    
    # should only be run if verify is zero
    TCRB.list.subset[[sample]] <- data.frame(aminoAcid = unique(meta_sub$clonotype_id)) %>% 
      mutate(count = table(meta_sub$clonotype_id)[match(aminoAcid,names(table(meta_sub$clonotype_id)))]
                                             ) %>% mutate(
                               frequencyCount = count/sum(count),
                               estimatedNumberGenomes = count,
                               vFamilyName = meta_sub$cell_TRAV[match(aminoAcid, meta_sub$clonotype_id)],
                               jFamilyName = meta_sub$cell_TRAJ[match(aminoAcid, meta_sub$clonotype_id)])
  }
  
  # # Can use metadata (containing additional information on groups) to subset data
  # TCRB.metadata <- read.csv(system.file("extdata", "TCRB_metadata.csv", package = "LymphoSeq"))
  # 
  # selected <- as.character(TCRB.metadata[TCRB.metadata$phenotype == "Unsorted" & 
  #                                          TCRB.metadata$day > 300, "samples"])
  # TCRB.list.selected <- TCRB.list[selected]
  # names(TCRB.list.selected)
  
  # A productive sequence is defined as a sequences that is in frame and does not have an early stop codon
  #   can combine by either aminoAcid or nucleotide sequence
  productive.TRB.aa <- productiveSeq(file.list = TCRB.list.subset, aggregate = "aminoAcid", 
                                     prevalence = FALSE)
  
  # count is the number of times a sequence has appeared in the data, frequencyCount is the proportion (count / total count),
  #   estimatedNumberGenomes (? - appears to be the same as counts)
  
  # clonality generates a statistics table with samples, totalSequences, uniqueProductiveSequences, topProductiveSequence
  #   (percentage frequency of the top productive sequence in each group), clonality (Shannon Index = SUM(p_i / log2(p_i)), where p_i = frequency of clonotype i)
  #   clonality is scored between 0 and 1, with 0 indicating that the clonotype sequences within a population all have the same
  #   frequency while 1 indicating that the population is dominated by one particular clonotype sequence
  
  # Gini coefficient is also a measure of species heterogeneity, you have a graph of Cumulative % of Reads (y-axis) vs Cumulative % of Unique Sequences (x-axis)
  #   If species proportion are all equal, you have a straight line (1:1) correlative between Cumulative Reads and Unique Sequences
  #   If species proportion are different, you will have a curve.
  
  clonality(file.list = TCRB.list.subset)
  
  IGH.path <- system.file("extdata", "IGH_sequencing", package = "LymphoSeq")
  
  IGH.list <- readImmunoSeq(path = IGH.path)
  
  # Clonality (diversity) measures does not account for similarity across sequences (whether a predominantly occuring clonotype sequence might be similar to other,
  #   less frequently occuring clonotype sequences)
  #   Uses Edit thresholds as measure of similarity (number of transformations it takes to change one sequence to another, fewer transformations ~ parsimony = more likely to be similar)
  #   Clonal relatedness is scored from 0 to 1, with 1 indicating that all sequences within a sample are related (based on a Edit Threshold)
  
  clonalRelatedness(list = TCRB.list.subset, editDistance = 200)
  
  productive.IGH.nt <- productiveSeq(file.list = IGH.list, aggregate = "nucleotide")
  
  # Draws phylogenetic tree to visualize clonotype similarities within a sample
  # phyloTree(list = TCRB.list.subset, sample = "IGH_MVQ92552A_BL", type = "nucleotide", 
  #           layout = "rectangular")
  
  alignSeq(list = productive.IGH.nt, sample = "IGH_MVQ92552A_BL", type = "aminoAcid", 
           method = "ClustalW", output = "consule")
  
  # Visualization of clonality - Gini Coefficient
  lorenz_curv <- 
    lorenzCurve_mod(samples = names(productive.TRB.aa), 
                    list = productive.TRB.aa) + scale_color_manual(values = custom_colors_trt)
  
  ggsave(here::here("results", "figures", paste0("lorenz_", tolower(gsub("_", "", cell_type)), "_hi_res.png")), lorenz_curv, width = 12, height = 10, dpi = 800)
  
  topSeqsPlot(list = productive.TRB.aa, top = 20)
  
  # Do pairwise comparisons of clonotype sequences within T-cell TCR (or B-cell IGH) data
  #   For example, whether the clonotype sequences in Day21_PTCy is similar to those in Day21_PBS
  
  bhattacharyya.matrix <- bhattacharyyaMatrix(productive.seqs = productive.TRB.aa)
  bhattacharyya.matrix
  
  similarity.matrix <- similarityMatrix(productive.seqs = productive.TRB.aa)
  similarity.matrix
  
  pairwisePlot(matrix = bhattacharyya.matrix)
  
}
