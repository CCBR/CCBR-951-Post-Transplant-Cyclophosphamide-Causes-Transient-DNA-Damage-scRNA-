library(here)
## --------- ##
## Libraries ##
## --------- ##

library(stringr)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
library(EnhancedVolcano)
library(grid)

## -------------------------------- ##
## User-Defined Template Parameters ##
## -------------------------------- ##
## -------- Main Loop -------- ##

df.orig <- read.csv(here::here("data", "inputs", "Vb6_limma_DEG_results.csv"))
genesmat <- read.csv(here::here("data", "inputs", "Vb6_limma_DEG_results.csv"))

# Which significance column to use per contrast: "pval" (raw) or "adjpval" (FDR)
stattype <- "pval"

volcols <- colnames(genesmat)
statcols <- volcols[grepl("logFC", volcols)]
contrasts <- unique(gsub("_logFC","",statcols))   

Plots <- list()
df_outs <- list()

for (contrast in contrasts) {
  
  tstatcol <- paste0(contrast,"_","tstat")
  
  #Basic Parameters:
  label.col <- "Gene"
  sig.col <- paste0(contrast,"_",stattype)
  pCutoff  = 0.05
  lfc.col <- paste0(contrast,"_logFC")
  FCcutoff = 1
  
  #Label Parameters
  value_to_sort_the_output_dataset <- "p-value"
  no_genes_to_label <- 20
  use_only_addition_labels <- F
  
  if(contrast == "day7_ptcy_Treg.day7_pbs_Treg"){
    additional_labels <- c("Ctla4","mt-Atp8","Icos","Tigit","Il7r","Il2rb","mt-Co1")
  } else if (contrast == "late_ptcy_Treg.late_pbs_Treg"){
    additional_labels <- c("Klrg1","Ccl6","Ccl4","mt-Co2","mt-Atp6","Il2ra","Gzmb","Lag3","Ctla4","Il7r")
  } else if (contrast == "day7_ptcy_CD4.day7_pbs_CD4"){
    additional_labels <- c("Gzmb","Il7r","mt-Co1","mt-Co2","Tigit","mt-Atp8")
  } else {
    additional_labels <- c("Ccl5","Nkg7","Gzma","Gzmb","mt-Atp6","mt-Co2","Tigit","Il7r","Nfkbia","Ccl4")
  }
  
  is_red <- T
  use_labSize <- 5
  gene_labSize <- 8
  
  #Title and Axis labels Parameters
  change_sig_name <- "log(p)"
  change_lfc_name <- "FC"
  title <- ""
  
  #subtitle <- ""
  use_custom_lab <- F
  
  #Plot Parameters
  ylim <- 0
  custom_xlim <- ""
  xlim_additional <- 0.2
  ylim_additional <- 0.2
  axisLabSize <- 24
  pointSize <- 2
  
  ## --------------- ##
  ## Main Code Block ##
  ## --------------- ##
  
  rank <- list()
  for(i in 1:length(lfc.col)){
    lfccol <- lfc.col[i]
    sigcol <- sig.col[i]
    columns_of_interest <- c(label.col,lfc.col[i],sig.col[i])
    df <- df.orig %>% dplyr::select(one_of(columns_of_interest)) %>% 
      mutate(!!sym(lfccol) := replace_na(!!sym(lfccol), 0)) %>%
      mutate(!!sym(sigcol) := replace_na(!!sym(sigcol), 1)) 
    #mutate(.data[[lfc.col[i]]] = replace_na(.data[[lfc.col[i]]], 0)) %>%
    #mutate(.data[[sig.col[i]]] = replace_na(.data[[sig.col[i]]], 1)) 
    if (use_custom_lab==TRUE){
      if (nchar(change_lfc_name)==0){lfc_name = lfc.col[i]}
      if (nchar(change_sig_name)==0){sig_name = sig.col[i]}
      colnames(df) <- c(label.col,change_lfc_name, sig_name)
    } else {
      lfc_name = lfc.col[i]
      sig_name = sig.col[i]
    }
    
    group <- gsub("_pval|p_val_","",sig_name)
    rank[[i]] <- -log10(df[[sig_name]]) * sign(df[[lfc_name]]) 
    names(rank)[i] <- paste0("C_",group,"_rank")
    
    cat(paste0("Genes in initial dataset: ", nrow(df),"\n"))
    
    #Select top genes by logFC or Significance
    
    if (value_to_sort_the_output_dataset=="fold-change") {
      df <- df %>% dplyr::arrange(desc(.data[[lfc_name]]))
    } else if (value_to_sort_the_output_dataset=="p-value") {
      df <- df %>% dplyr::arrange(.data[[sig_name]]) 
    }
    
    if (is_red) {
      df_sub <- df[df[[sigcol]] <= pCutoff & abs(df[[lfccol]]) >= FCcutoff, ]
    } else {
      df_sub <- df
    }
    
    genes_to_label <- as.character(df_sub[1:no_genes_to_label,label.col])
    
    # Also label the most extreme fold-change genes on each side (far left/right
    # dots), which may not rank highly by p-value alone.
    n_extreme_fc <- 5
    extreme_fc_high <- df_sub %>% dplyr::arrange(desc(.data[[lfccol]])) %>%
      dplyr::slice_head(n = n_extreme_fc) %>% dplyr::pull(!!sym(label.col))
    extreme_fc_low <- df_sub %>% dplyr::arrange(.data[[lfccol]]) %>%
      dplyr::slice_head(n = n_extreme_fc) %>% dplyr::pull(!!sym(label.col))
    genes_to_label <- unique(c(genes_to_label, as.character(extreme_fc_high), as.character(extreme_fc_low)))
    #        additional_labels <- unlist(str_split(additional_labels,","))
    ## Modifying Additional Labels List:
    ## Replace commas with spaces and split the string
    split_values <- unlist(strsplit(gsub(",", " ", additional_labels), " "))
    additional_labels <- split_values[split_values != ""]
    
    filter <- additional_labels %in% df[,label.col]
    missing_labels <- additional_labels[!filter]
    additional_labels <- additional_labels[filter]
    
    if(length(missing_labels) > 0){
      cat("Could not find:\n")
      print(missing_labels)
    }
    
    if(use_only_addition_labels){
      genes_to_label <- additional_labels
    }else{
      genes_to_label <- unique(append(genes_to_label, additional_labels))
    }
    
    significant = vector(length = nrow(df))
    significant[] = "Not significant"
    significant[which(abs(df[,2]) > FCcutoff)] = "Fold change only"
    significant[which(df[,3] < pCutoff)] = "Significant only"
    significant[which(abs(df[,2]) > FCcutoff & df[,3] < pCutoff)] = "Significant and fold change"
    print(table(significant))
    
    # fix pvalue == 0
    shapeCustom <- rep(19,nrow(df))
    maxy <-  max(-log10(df[[sig_name]]), na.rm=TRUE)
    if(ylim > 0){
      maxy <- ylim
    }
    
    cat(paste0("Maxy: ",maxy,"\n"))
    if(maxy == Inf){
      # Sometimes, pvalues == 0
      keep <- df[[sig_name]] > 0
      df[[sig_name]][!keep] <- min(df[[sig_name]][keep])
      shapeCustom[!keep] <- 17
      
      maxy <- -log10(min(df[[sig_name]][keep]))
      cat("Some p-values equal zero. Adjusting y-limits.\n")
      cat(paste0("Maxy adjusted: ",maxy,"\n"))
      
    }
    
    # By default, nothing will be greater than maxy. User can set this value lower
    keep <- -log10(df[[sig_name]]) <= maxy
    df[[sig_name]][!keep] <- maxy
    shapeCustom[!keep] <- 17
    
    names(shapeCustom)<- rep("Exact",length(shapeCustom))
    names(shapeCustom)[shapeCustom == 17] <- "Adjusted"
    
    #Remove if nothin' doin'
    if(all(shapeCustom == 19)){
      shapeCustom <- NULL
    }
    
    maxy <- ceiling(maxy)
    
    if (grepl("log",lfc.col[i]) ){
      xlab <- bquote(~Log[2]~ "fold change")
    } else {
      xlab <- "Fold change"
    }
    if (grepl("adj",sig.col[i])){
      ylab <- bquote(~-Log[10]~ "FDR")
    } else {
      ylab <- bquote (~-Log[10]~ "p-value")
    }
    if(use_custom_lab){
      if(lfc_name != lfc.col[i]){
        xlab <- gsub("_"," ",lfc_name)
      }
      if (sig_name != sig.col[i]){ 
        ylab <- gsub("_"," ",sig_name)
      }
    }
    
    ## X-axis custom range change:
    if (custom_xlim == "") {
      xlim=c(floor(min(df[,lfc_name])) - xlim_additional,ceiling(max(df[,lfc_name]))+ xlim_additional)
    } else if (grepl(",", custom_xlim) == FALSE) {
      xlim=c(-1*as.numeric(trimws(custom_xlim)), as.numeric(trimws(custom_xlim)))
    } else {
      split_values <- strsplit(custom_xlim, ",")[[1]]
      
      # Trim whitespace and convert to numeric values
      x_min <- as.numeric(trimws(split_values[1]))
      x_max <- as.numeric(trimws(split_values[2]))
      
      xlim <- c(x_min, x_max)
    }
    
    subtitle_new <- gsub("\\.Set[1|2|3]_Day3","",group)
    subtitle_new <- gsub("\\.","-",subtitle_new)
    
    # Use the full data range so all dots are visible (no clipping)
    ylim_to_use <- maxy + ylim_additional
    
    p <- EnhancedVolcano( df,x=lfc_name,y=sig_name,
                          lab=rep("", nrow(df)),
                          selectLab = NULL,
                          title=subtitle_new,
                          xlab=xlab,
                          ylab=ylab,
                          xlim=xlim,
                          ylim=c(0, ylim_to_use),
                          pCutoff=pCutoff,
                          FCcutoff=FCcutoff,
                          axisLabSize=axisLabSize,
                          labSize=use_labSize,
                          pointSize=pointSize,
                          shapeCustom=shapeCustom
    ) + theme(legend.position = "none", plot.title = element_text(hjust = 0.5, size = 14),
              axis.title.x = element_blank(),
              axis.title.y = element_blank(),
              axis.text.x = element_text(colour = "black"),
              axis.text.y = element_text(colour = "black")) + labs(caption = NULL, subtitle = NULL) +
      # Jittered labels connected to their dot via a small arrow.
      # ggrepel has no literal "max segment length" parameter, so we approximate
      # a length cap by pulling labels strongly back toward their point
      # (high force_pull, low force) and keeping padding/jitter small.
      geom_text_repel(
        data = subset(df, df[[label.col]] %in% genes_to_label &
                        abs(df[[lfc_name]]) >= FCcutoff & df[[sig_name]] < pCutoff),
        aes(
          x = !!sym(lfc_name),
          y = -log10(!!sym(sig_name)),
          label = !!sym(label.col)
        ),
        size = gene_labSize,
        fontface = "bold",
        color = "black",
        box.padding = 0.6,
        point.padding = 0.5,
        force = 0.5,
        force_pull = 2,
        max.overlaps = Inf,
        min.segment.length = 0,
        #position = position_jitter(width = 0.1, height = 0.1, seed = 4821),
        segment.color = "black",
        segment.size = 0.4,
        arrow = arrow(length = unit(0.008, "npc"), type = "open")
      )
    #print(p)   
    ## Adding interactive plot with no labels:
    p_empty <- EnhancedVolcano( df,x=lfc_name,y=sig_name,
                                lab = rep("", nrow(df)),  # Setting labels to empty strings
                                selectLab = NULL,
                                title=title, #CHANGE NW: See line 78
                                subtitle <- group,
                                xlab=xlab,
                                ylab=ylab,
                                xlim=xlim,
                                ylim=c(0, maxy + ylim_additional),
                                pCutoff=pCutoff,
                                FCcutoff=FCcutoff,
                                axisLabSize=axisLabSize,
                                labSize=use_labSize,
                                pointSize=pointSize,
                                shapeCustom=shapeCustom
    )
    ##        print(p_empty)   
    
    # Extract the data used for plotting
    plot_data <- ggplot_build(p_empty)$data[[1]]
    
    pxx <- p_empty +
      xlab("Fold Change") +  # Simplify x-axis label
      ylab("Significance") + # Simplify y-axis label
      theme_minimal() +
      geom_point(aes(
        text = paste("Gene:", df[[label.col]], 
                     "<br>Log2FC:", df[[lfc_name]], 
                     "<br>P-value:", df[[sig_name]]),
        colour = as.character(plot_data$colour),
        fill = as.character(plot_data$colour)  # Set fill to the same as colour
      ), 
      shape = 21,  # Shape that supports both colour and fill
      size = 2,  # Size of the points
      stroke = 0.1  # Stroke width
      ) + scale_fill_identity()
    
    Plots[[contrast]] <- p
  }
  
  out_dir <- here::here("results", "figures", "volcanoes_Vb6")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  filename <- file.path(out_dir, paste0("volc_",contrast,".png"))
    ggsave(filename,
           p, width = 12, height = 7, dpi = 600)

  #df.final <- cbind(df.orig, do.call(cbind, rank))
}
