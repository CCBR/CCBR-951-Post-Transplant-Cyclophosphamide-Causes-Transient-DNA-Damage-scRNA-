library(here)
library(dplyr)
library(ggplot2)

## -------------------------------- ##
## Celltype proportion barplot      ##
## MS_Celltype_1 by Treatment_Timepoint ##
## -------------------------------- ##

# Order timepoints: Day0, Day3, Day7 PBS, Day7 PTCy, Day21 PBS, Day21 PTCy
timepoint_order <- c("Day0", "Day3", "Day7-PBS", "Day7-PTCy", "Day21-PBS", "Day21-PTCy")

# Two-line x-axis labels: Timepoint on top, Treatment below, no dash
label_map <- c(
  "Day0" = "Day0",
  "Day3" = "Day3",
  "Day7-PBS" = "Day7\nPBS",
  "Day7-PTCy" = "Day7\nPTCy",
  "Day21-PBS" = "Day21\nPBS",
  "Day21-PTCy" = "Day21\nPTCy"
)

# Custom colors matched to provided legend image
celltype_colors <- c(
  "T-helper" = "#B3D67A",
  "Naive" = "#F2B769",
  "Cytotoxic_Double_pos" = "#7FA8D4",
  "Cytotoxic_Cd8_pos" = "#E1807D",
  "Cytotoxic_Cd4_pos" = "#C6B8D9",
  "Chemokine" = "#FFFFB3",
  "Activated" = "#A8D8C9"
)

# Requires the Seurat object with MS_Celltype_1 created by 08_pseudotime_cytotoxic.R
if (!exists("so") || !"MS_Celltype_1" %in% colnames(so@meta.data)) source(here::here("scripts", "08_pseudotime_cytotoxic.R"))

prop_df <- so@meta.data %>%
  mutate(Treatment_Timepoint = factor(Treatment_Timepoint, levels = timepoint_order)) %>%
  filter(!is.na(Treatment_Timepoint), !is.na(MS_Celltype_1)) %>%
  dplyr::count(Treatment_Timepoint, MS_Celltype_1) %>%
  group_by(Treatment_Timepoint) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

g <- ggplot(prop_df, aes(x = Treatment_Timepoint, y = prop, fill = MS_Celltype_1)) +
  geom_col(position = "stack") +
  scale_fill_manual(values = celltype_colors) +
  scale_x_discrete(labels = label_map) +
  theme_classic() +
  xlab("Treatment / Timepoint") +
  ylab("Proportion of cells") +
  labs(fill = "Cell type")

# print(g)

ggsave(here::here("results", "figures", "MS_Celltype_Proportions_Barplot.pdf"), g, width = 8, height = 6)
