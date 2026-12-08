library(limma)
library(ggplot2)
library(edgeR)
library(stringr)
library(sva)
library(gridExtra)
library(reshape2)
library(grid)
library(gtable)
library(dplyr)
library(tibble)
library(tidyr)

##=====================##
## Load and prep data  ##
##=====================##

counts_matrix <- pseudobulk
sample_metadata <- read.csv("T4c dlmeta.csv")

# Create pseudobulk sample identifier
sample_metadata$pb_sample <- paste0(
  gsub("_", ".", sample_metadata$orig_ident),
  "_",
  toupper(sample_metadata$Foxp3_Cd25)
)

# Get available pseudobulk samples
available_pb_samples <- colnames(counts_matrix)[-1]

# Filter metadata to only samples in pseudobulk
sample_metadata_filt <- sample_metadata[sample_metadata$pb_sample %in% available_pb_samples, ]

# Reorder to match pseudobulk column order
sample_metadata_filt <- sample_metadata_filt[match(available_pb_samples, sample_metadata_filt$pb_sample), ]
rownames(sample_metadata_filt) <- available_pb_samples

cat("Sample metadata dimensions:", dim(sample_metadata_filt), "\n")
cat("Counts matrix dimensions:", dim(counts_matrix), "\n")
cat("Samples in analysis:\n")
print(table(sample_metadata_filt$Foxp3_Cd25))

##=====================##
## Design matrix setup ##
##=====================##

# Simple two-level comparison: Treg (TRUE) vs non-Treg (FALSE)
design <- model.matrix(~0 + Foxp3_Cd25, data = sample_metadata_filt)
colnames(design) <- c("nonTreg", "Treg")

cat("\nDesign matrix:\n")
print(head(design, 10))
cat("\nSample sizes:\n")
print(colSums(design))

##=====================##
## Limma analysis      ##
##=====================##

# Prepare count matrix - must be numeric
counts_matrix.mat <- as.matrix(counts_matrix[, available_pb_samples])
mode(counts_matrix.mat) <- "numeric"

# Fit linear model
fit <- lmFit(counts_matrix.mat, design)

# Define contrast: Treg vs non-Treg
cm <- makeContrasts(Treg_vs_nonTreg = Treg - nonTreg, levels = design)
fit2 <- contrasts.fit(fit, cm)

# Apply moderated t-test
fit2 <- eBayes(fit2)

# Get results
results <- topTable(fit2, adjust.method = "BH", number = Inf)
results <- results %>% rownames_to_column("Gene") %>% as.data.frame()

cat("\nTop 20 differentially expressed genes (Treg vs non-Treg):\n")
print(results[1:20, c("Gene", "logFC", "AveExpr", "P.Value", "adj.P.Val")])

# Thresholds
upreg_sig <- sum(results$adj.P.Val < 0.05 & results$logFC > 0)
downreg_sig <- sum(results$adj.P.Val < 0.05 & results$logFC < 0)
upreg_lfc <- sum(results$adj.P.Val < 0.05 & results$logFC > 1)
downreg_lfc <- sum(results$adj.P.Val < 0.05 & results$logFC < -1)

cat("\n==== SUMMARY ====\n")
cat("Significant genes (adjP < 0.05):\n")
cat("  Upregulated in Treg:", upreg_sig, "\n")
cat("  Downregulated in Treg:", downreg_sig, "\n")
cat("Significant genes with |logFC| > 1 (adjP < 0.05):\n")
cat("  Upregulated in Treg:", upreg_lfc, "\n")
cat("  Downregulated in Treg:", downreg_lfc, "\n")

# Save results
write.csv(results, "limma_DEG_Treg_vs_nonTreg.csv", row.names = FALSE)
cat("\nResults saved to limma_DEG_Treg_vs_nonTreg.csv\n")

# Volcano plot
results$sig <- ifelse(results$adj.P.Val < 0.05, 
                      ifelse(results$logFC > 0, "Up", "Down"),
                      "NS")

p <- ggplot(results, aes(x = logFC, y = -log10(adj.P.Val), color = sig)) +
  geom_point(alpha = 0.6, size = 2) +
  scale_color_manual(values = c("Up" = "#e74c3c", "Down" = "#3498db", "NS" = "#95a5a6")) +
  theme_classic() +
  labs(title = "Treg vs Non-Treg DE",
       x = "log2 Fold Change",
       y = "-log10 Adjusted P-value",
       color = "Status") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray")

print(p)
ggsave("limma_volcano_plot.png", p, width = 8, height = 6, dpi = 300)
ggsave("limma_volcano_plot.pdf", p, width = 8, height = 6)

cat("Volcano plot saved\n")

results
