library(here)
libs <- c("limma","ggplot2","edgeR","stringr","sva","gridExtra","reshape2","grid","gtable","dplyr","tibble","tidyr")
lapply(libs, require, character.only = TRUE)

if (!exists("pseudobulk")) source(here::here("scripts", "01_pseudobulk.R"))

counts_matrix <- pseudobulk
colnames(counts_matrix) <- gsub("[\\.|-]","_",colnames(counts_matrix))
colnames(counts_matrix) <- gsub("FALSE","CD4",colnames(counts_matrix))
colnames(counts_matrix) <- gsub("TRUE","Treg",colnames(counts_matrix))

sample_metadata <- read.csv(here::here("data", "inputs", "T4c_dlmeta.csv"))
sample_metadata$sample <- paste0(sample_metadata$orig_ident,"_",sample_metadata$Foxp3_Cd25)
sample_metadata$sample <- gsub("false","CD4",sample_metadata$sample)
sample_metadata$sample <- gsub("true","Treg",sample_metadata$sample)

sample_metadata$Trt_Time_Celltype <- gsub("FALSE","CD4",sample_metadata$Trt_Time_Celltype)
sample_metadata$Trt_Time_Celltype <- gsub("TRUE","Treg",sample_metadata$Trt_Time_Celltype)

samples_to_include = colnames(counts_matrix)[-1]
gene_names_column <- "Gene"
contrast_variable_column <- c("Trt_Time_Celltype")
contrasts <- c("Day7_PTCy_Treg-Day7_PBS_Treg","Day7_PTCy_CD4-Day7_PBS_CD4")
donor_variable_column = "replicate"
sample_names_column = "sample"

#Advanced:
use_mixed_model = FALSE
use_covariate = TRUE
return_matrix = TRUE
use_moderated = TRUE
fold_change_threshold = 1.2
first_pvalue_threshold = 0.05
second_pvalue_threshold = 0.01

##--------------- ##
## Error Messages ##
## -------------- ##

if(!all(make.names(colnames(counts_matrix))==colnames(counts_matrix))){
  print("Error: The following counts matrix column names are not valid:\n")
  print(colnames(counts_matrix)[make.names(colnames(counts_matrix))!=colnames(counts_matrix)])
  
  print("Likely causes are columns starting with numbers or other special characters eg spaces.")
  stop("Bad column names.")
}

if(use_mixed_model == TRUE && use_covariate == TRUE){
  warning(print("Running Mixed Model. If you want to run linear model using covariate, set Use Mixed Model to FALSE"))
}


## --------- ##
## Functions ##
## --------- ##

getgenelists <- function(FClimit,pvallimit,pval){
  upreggenes <- list()
  downreggenes <- list()  
  for(i in 1:length(contrasts)){
    if(pval == "pval"){
      finalres %>% dplyr::filter(.data[[colnames(FC)[i]]] > FClimit & .data[[colnames(pvals)[i]]] < pvallimit) %>% pull(Gene) %>% length() -> upreggenes[[i]] 
      finalres %>% dplyr::filter(.data[[colnames(FC)[i]]] < -FClimit & .data[[colnames(pvals)[i]]] < pvallimit) %>% pull(Gene) %>% length() -> downreggenes[[i]]        
    } else {
      finalres %>% dplyr::filter(.data[[colnames(FC)[i]]] > FClimit & .data[[colnames(pvaladj)[i]]] < pvallimit) %>% pull(Gene) %>% length() -> upreggenes[[i]] 
      finalres %>% dplyr::filter(.data[[colnames(FC)[i]]] < -FClimit & .data[[colnames(pvaladj)[i]]] < pvallimit) %>% pull(Gene) %>% length() -> downreggenes[[i]] 
    }
  }
  names(upreggenes) <- contrasts
  names(downreggenes) <- contrasts
  allreggenes <- rbind(unlist(upreggenes),unlist(downreggenes))
  rownames(allreggenes) <- c(paste0("upreg>",FClimit, ", ",pval,"<",pvallimit),paste0("downreg<-",FClimit, ", ",pval,"<",pvallimit))
  return(allreggenes)
}

## --------------- ##
## Main Code Block ##
## --------------- ##

sample_metadata <- sample_metadata %>% dplyr::filter(.data[[sample_names_column]] %in% samples_to_include)
# Remove any duplicate entries based on sample_names_column
sample_metadata <- sample_metadata[!duplicated(sample_metadata[[sample_names_column]]), ]
rownames(sample_metadata) <- sample_metadata[[sample_names_column]]

##Make sure the counts matrix matches sample names
counts_matrix %>% select(any_of(c(gene_names_column,samples_to_include))) -> counts_matrix
counts_matrix %>% group_by(.data[[gene_names_column]]) %>% summarise_all(sum) -> counts_matrix
# Convert back to data frame and set gene names as rownames
counts_matrix <- as.data.frame(counts_matrix)
genes <- counts_matrix[[gene_names_column]]
counts_matrix.mat <- counts_matrix[, sample_metadata[[sample_names_column]], drop = FALSE]
rownames(counts_matrix.mat) <- genes


dm.formula <- as.formula(paste("~0 +", paste(contrast_variable_column, sep=":", collapse=":")))
design <- model.matrix(dm.formula,sample_metadata)
for(i in 1:length(contrast_variable_column)){
  colnames(design) <- gsub(contrast_variable_column[i],"",colnames(design)) 
}
colnames(design) <- gsub(":",".",colnames(design))

#Remove non-estimable factors from design:
nonest0 <- colnames(design[,colSums(design) == 0])
nonest1 <- colnames(design[,colSums(design) == 1])

design1 <- as.data.frame(design) %>% select(nonest1) %>% as.matrix()
samp_to_remove <- rownames(which(design1 == 1, arr.ind=TRUE))

nonest <- c(nonest0,nonest1)
design <- design[!rownames(design) %in% samp_to_remove,]
design <- design[,!colnames(design) %in% nonest]

#Remove from sample metadata and counts matrix

counts_matrix.mat.filt <- counts_matrix.mat[,!colnames(counts_matrix.mat) %in% samp_to_remove] %>% as.data.frame
rownames(counts_matrix.mat.filt) <- rownames(counts_matrix.mat)
sample_metadata.filt <- sample_metadata %>% dplyr::filter(!.data[[sample_names_column]] %in% samp_to_remove)

#Run duplicate correlation and lmfit:
if(use_mixed_model == TRUE){
  cat("statistical formula:\n")
  print(dm.formula)
  cat("Running linear mixed model")
  corfit <- duplicateCorrelation(counts_matrix.mat.filt,design,block=sample_metadata.filt[[donor_variable_column]]) 
  fit <- lmFit(counts_matrix.mat.filt, design, block=sample_metadata.filt[[donor_variable_column]], correlation=corfit$consensus.correlation)
} else {
  #Combine columns if 2-factor analysis
  if(length(contrast_variable_column)>1){
    sample_metadata.filt %>% dplyr::mutate(contmerge = paste0(.data[[contrast_variable_column[1]]],".",.data[[contrast_variable_column[2]]])) -> sample_metadata.filt
  } else {
    sample_metadata.filt %>% dplyr::mutate(contmerge = .data[[contrast_variable_column]]) -> sample_metadata.filt
  }
  
  if(use_covariate == TRUE){
    dm.formula <- as.formula(paste("~0 +", paste("contmerge", paste(donor_variable_column, sep="+", collapse="+"),sep="+")))
    cat("statistical formula:\n")
    print(dm.formula)
    cat("Running linear model, blocking on donor/batch")
    design=model.matrix(dm.formula, sample_metadata.filt)
    colnames(design) <- gsub("contmerge","",colnames(design))
  } else {
    dm.formula <- as.formula(~0 + contmerge)
    cat("statistical formula:\n")
    print(dm.formula)
    cat("Running linear model")
    design=model.matrix(dm.formula, sample_metadata.filt)
    colnames(design) <- gsub("contmerge","",colnames(design))
  }
  fit <- lmFit(counts_matrix.mat.filt, design)
}
cm <- makeContrasts(contrasts = contrasts, levels=design)
fit <- contrasts.fit(fit, cm)

if(use_moderated == TRUE){
  fit <- eBayes(fit)
  pvals <- fit$p.value
  tstat <- fit$t
} else {
  tstat <- fit$coef / fit$stdev.unscaled / fit$sigma
  pvals <- 2 * pt(-abs(tstat), df=fit$df.residual)
}

colnames(pvals) <- paste0(colnames(pvals),"_pval")
colnames(pvals) <- gsub("\\(","",gsub("\\)","",colnames(pvals)))   
logFC <- fit$coefficients
colnames(logFC) <- paste0(colnames(logFC),"_logFC")
FC <- 2^fit$coefficients
FC = ifelse(FC<1,-1/FC,FC)
colnames(FC) <- paste0(colnames(FC),"_FC")
colnames(FC) <- gsub("\\(","",gsub("\\)","",colnames(FC)))
colnames(tstat) <- paste0(colnames(tstat),"_tstat")
pvaladj <- apply(pvals,2,function(x) p.adjust(x,"BH"))
colnames(pvaladj) <- paste(colnames(fit$coefficients),"adjpval",sep="_")
colnames(pvaladj) <- gsub("\\(","",gsub("\\)","",colnames(pvaladj)))

results <- cbind(logFC,FC,tstat,pvals,pvaladj)
colnames(results) <- gsub(" - ","-",colnames(results))
colnames(results) <- gsub("\\(","",gsub("\\)","",colnames(results)))

if(return_matrix == TRUE){
  results = as.data.frame(cbind(results, counts_matrix.mat.filt))
}

finalres <- as.data.frame(results) %>% rownames_to_column("Gene") 

#Add information on Contrasts to output
idxcols <- c()
for(i in 1:length(contrast_variable_column)){
  idx <- colnames(sample_metadata.filt) == (contrast_variable_column[i])
  idxcols[i] <- which(idx == TRUE)
}

sample_metadata.filt %>% select(.data[[donor_variable_column]],idxcols) -> seltable
if(length(contrast_variable_column) == 2){
  suppressWarnings(seltable %>% pivot_wider(names_from = .data[[contrast_variable_column[1]]], values_from = .data[[contrast_variable_column[2]]]) %>% as.data.frame() -> seltable.wide)
} else {
  suppressWarnings(seltable %>% pivot_wider(names_from = .data[[contrast_variable_column]], values_from = .data[[contrast_variable_column]]) %>% as.data.frame() -> seltable.wide)    
}

#Print out sample numbers:
seltable.wide <- replace(seltable.wide, is.na(seltable.wide), "")
for(i in seq_along(colnames(seltable.wide))){
  if(class(seltable.wide[[i]]) == "list"){
    seltable.wide[[i]] <- unlist(lapply(seltable.wide[[i]], function(x) paste(x,collapse=",")))
  }
}
table <- tableGrob(seltable.wide, theme=ttheme_default(base_size = 10) )
sampsize <- colSums(design)
titleval <- "Please note Sample size:"
titletext <- paste(names(sampsize), sampsize, sep = "=", collapse = " \n ") 
titleall <- paste(titleval,"\n",titletext,"\n\n\n")

contrast <- colnames(cm)
connames <- strsplit(contrast,"-")
connames <- lapply(connames,function(x) {gsub("\\(","",gsub("\\)","",x))})
contrastsize <- lapply(connames,function(x) sampsize[unlist(x)])
footnotetext <- paste(contrast, contrastsize, sep = " : ", collapse = "\n") 
footnotetext <- paste("\n\n\nContrasts:\n",footnotetext)

textall <- textGrob(paste0(titleall, footnotetext),gp=gpar(fontsize=10))

#Print out genelist sizes for typical cutoffs:
FCpval1 <- getgenelists(FClimit = fold_change_threshold, pvallimit = first_pvalue_threshold,"pval")
FCpval2 <- getgenelists(FClimit = fold_change_threshold, pvallimit = second_pvalue_threshold,"pval")
FCadjpval1 <- getgenelists(FClimit = fold_change_threshold, pvallimit = first_pvalue_threshold,"adjpval")
FCadjpval2 <- getgenelists(FClimit = fold_change_threshold, pvallimit = second_pvalue_threshold,"adjpval")

wraplines <- function(y){
  j = unlist(strsplit(y,"-"))
  k = strwrap(j, width = 10)
  l = paste(k,collapse="\n-")
  return(l)
}

pvaltab <- rbind(FCpval1,FCpval2,FCadjpval1,FCadjpval2)
colnames(pvaltab) <- sapply(colnames(pvaltab), function(x) wraplines(x))
table2 <- tableGrob(pvaltab, theme=ttheme_default(base_size = 10))

title2 <- "DEG lists from contrasts:"
t2 <- textGrob(title2, gp = gpar(fontsize = 15))
padding <- unit(1,"line")
table2 <- gtable_add_rows(table2, heights = grobHeight(t2) + padding, pos = 0)
table2 <- gtable_add_rows(table2, heights = grobHeight(t2) + padding, pos = 0)
table2 <- gtable_add_grob(table2, t2, t = 1, l = 1, r = ncol(table2))
table2$layout$clip <- "off"

#Print 2 tables and other info:
layout <- rbind(c(1,2),
                c(1,2),
                c(4,4))
grid.newpage()
grid.arrange(textall, table, table2, layout_matrix=layout)
grid.newpage()
grid.draw(textall)
grid.newpage()
grid.draw(table)
grid.newpage()
grid.draw(table2)

#return(finalres)

write.csv(finalres, here::here("results", "tables", "T4C_limma_DEG_results.csv"), row.names = FALSE)
