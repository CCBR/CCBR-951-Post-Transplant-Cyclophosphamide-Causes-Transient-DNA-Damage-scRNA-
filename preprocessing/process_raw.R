
suppressMessages(library(Seurat))
suppressMessages(library(reshape2))
suppressMessages(library(tidyverse))
suppressMessages(library(gridExtra))
suppressMessages(library(RColorBrewer))
suppressMessages(library(stringr))

localFilePaths <- CCBR_951_Data
if(class(localFilePaths)=='RFilePaths'){
  print(paste0('File Type: ',class(localFilePaths)))
  localFilePaths <- localFilePaths$value[grepl(".h5",localFilePaths$value)]
  
}else if(class(localFilePaths)=='FoundryTransformInput'){
  print(paste0('File Type: ',class(localFilePaths)))
  fs <- localFilePaths$fileSystem()
  localFilePaths <- fs$ls(glob="*.h5")
  localFilePaths <- lapply(localFilePaths, function(file) { return(fs$get_path(file$path, 'r')) })
  
}else{
  stop("\n \n h5 files not correctly imported into Workbook")
}

Split_H5 <- FALSE
Protein <- TRUE 
Cell_hash <- FALSE

subsetRegex = eval(parse(text=gsub('\\[\\]','c()','c()')))
Keep <- TRUE
if (length(subsetRegex) > 0) {
  if (Keep == TRUE){
    for (i in length(subsetRegex)) {
      localFilePaths <- localFilePaths[grepl(subsetRegex[[i]],localFilePaths)]
    }
  }
  else{
    for (i in length(subsetRegex)) {
      localFilePaths <- localFilePaths[!grepl(subsetRegex[[i]],localFilePaths)]
    }
  }
}

obj.list <- lapply(localFilePaths, function(x) { return(Read10X_h5(x, use.names=TRUE)) })
rename = TRUE
if (rename == FALSE){
  names(obj.list) <- lapply(localFilePaths, basename)
  names(obj.list) <- sapply(names(obj.list), function(x) gsub("_filtered(\\w+)?.h5","", x))
  names(obj.list) <- sapply(names(obj.list), function(x) gsub("\\.(\\w+)?","", x))
} else {
  names(obj.list) <- c("Day0_rep1_no_treatment","Day3_rep1_no_treatment","Day7_rep1_PBS","Day7_rep1_PTCy","Day21_rep1_PBS","Day21_rep1_PTCy","Day0_rep2_no_treatment","Day3_rep2_no_treatment","Day7_rep2_PBS","Day7_rep2_PTCy","Day21_rep2_PBS","Day21_rep2_PTCy")
  obj.list <- obj.list[sort(names(obj.list))]
}

mincells = 3
mingenes = 200
organism = "Mouse"

mitoch = "^mt-"
cc.genes$g2m.genes= str_to_title(cc.genes$g2m.genes)
cc.genes$s.genes = str_to_title(cc.genes$s.genes)

seurat_object <- function(i) {
  
  so.nf <- so.orig.nf[[i]]
  so.nf <- NormalizeData(so.nf, normalization.method = "LogNormalize", scale.factor = 10000)
  so.nf[["percent.mt"]] <- PercentageFeatureSet(object = so.nf, pattern = mitoch)
  so.nf$log10GenesPerUMI <- log10(so.nf$nFeature_RNA) / log10(so.nf$nCount_RNA)
  
  if ("Protein" %in% names(so.nf)){
    so.nf <- NormalizeData(so.nf, assay = "Protein", normalization.method = "CLR")
  }
  
  if ("HTO" %in% names(so.nf)){
    so.nf <- NormalizeData(so.nf, assay = "HTO", normalization.method = "CLR")
  }
  
  so <- so.nf
  
  cat("\n\n")
  cat(names(obj.list)[i],":\n")
  so.origcount = dim(so.nf)[2]
  cat(paste0("Original Cell Count=", so.origcount),"\n")
  
  #Start with filtering here:
  maxgenes = 2500
  complexity = 0.5
  minUMI = 500
  MAD_gene <- TRUE
  ngenestdev <- mad(so@meta.data$nFeature_RNA)
  ngenemed <- median(so@meta.data$nFeature_RNA)
  ngenemaxlim <- ngenemed+(3*ngenestdev)
  gl = format(round(ngenemaxlim,0),nsmall=0)
  
  maxmitoch = 20
  
  MAD_mitoch <- TRUE
  mitostdev <- mad(so@meta.data$percent.mt)
  mitomed <- median(so@meta.data$percent.mt)
  mitomaxlim <- mitomed+(3*mitostdev)
  ml = format(round(mitomaxlim,2),nsmall=2)
  
  if (MAD_gene == TRUE & MAD_mitoch == TRUE) {
    cat(paste0("Gene Count Filter = low:",mingenes," high:",gl),"\n")
    cat(paste0("Mitochondrial Percentage Filter =",ml,"\n"))
    cat(paste0("Complexity Filter =",complexity,"\n"))
    so <- subset(so, cells = rownames(so@meta.data[which(so@meta.data$nFeature_RNA < ngenemaxlim & so@meta.data$percent.mt <= mitomaxlim & so@meta.data$log10GenesPerUMI > complexity), ]))
    perc.remain = (dim(so)[2]/so.origcount)*100
    perc.remain=formatC(perc.remain,format = "g",digits=3)
    cat(paste0("Filtered Cell Count=" ,dim(so)[2]),"\n")
    cat(paste0("Percent Remaining=" ,perc.remain,"%\n\n"))
  } else if (MAD_gene == FALSE & MAD_mitoch == TRUE) {
    cat(paste0("Gene Count Filter = low:", mingenes," high:", maxgenes),"\n")
    cat(paste0("Mitochondrial Percentage Filter =",ml,"\n"))
    so <- subset(so, cells = rownames(so@meta.data[which(so@meta.data$nFeature_RNA < maxgenes & so@meta.data$percent.mt <= mitomaxlim & so@meta.data$log10GenesPerUMI > complexity & so@meta.data$nCount_RNA > minUMI), ]))
    perc.remain = (dim(so)[2]/so.origcount)*100
    perc.remain=formatC(perc.remain,format = "g",digits=3)
    cat(paste0("Filtered Cell Count=" ,dim(so)[2]),"\n")
    cat(paste0("Percent Remaining=" ,perc.remain,"%\n\n"))
  } else if (MAD_gene == TRUE & MAD_mitoch == FALSE){
    cat(paste0("Gene Count Filter = low:",mingenes," high:",gl),"\n")
    cat(paste0("Mitochondrial Percentage Filter =", maxmitoch,"\n"))
    so <- subset(so, cells = rownames(so@meta.data[which(so@meta.data$nFeature_RNA < ngenemaxlim & so@meta.data$nFeature_RNA > mingenes & so@meta.data$percent.mt < maxmitoch & so@meta.data$log10GenesPerUMI > complexity & so@meta.data$nCount_RNA > minUMI), ]))
    perc.remain = (dim(so)[2]/so.origcount)*100
    perc.remain=formatC(perc.remain,format = "g",digits=3)
    cat(paste0("Filtered Cell Count=" ,dim(so)[2]),"\n")
    cat(paste0("Percent Remaining=" ,perc.remain,"%\n\n"))
  } else {
    cat(paste0("Gene Count Filter = low:", mingenes," high:", maxgenes),"\n")
    cat(paste0("Mitochondrial Percentage Filter =", maxmitoch,"\n"))
    so <- subset(so, cells = rownames(so@meta.data[which(so@meta.data$nFeature_RNA < maxgenes & so@meta.data$nFeature_RNA > mingenes & so@meta.data$percent.mt < maxmitoch & so@meta.data$log10GenesPerUMI > complexity & so@meta.data$nCount_RNA > minUMI), ]))
    perc.remain = (dim(so)[2]/so.origcount)*100
    perc.remain=formatC(perc.remain,format = "g",digits=3)
    cat(paste0("Filtered Cell Count=" ,dim(so)[2]),"\n")
    cat(paste0("Percent Remaining=" ,perc.remain),"\n\n")
  }
  
  plothist <- function(count.df,name){
    g=ggplot(count.df,aes(x=value,fill=filt)) + 
      theme_bw() +
      geom_histogram(binwidth=.05, alpha = 0.7, position="identity") +
      #geom_density(aes(x = value, colour = filt, linetype = filt)) +
      scale_fill_manual(values = c("#00AFBB", "#FC4E07")) +
      scale_color_manual(values = c("#00AFBB", "#FC4E07")) +
      labs(x = NULL) +
      theme(plot.title = element_text(size=6),legend.position='right',legend.text=element_text(size=10),
            legend.title=element_blank()) + 
      ggtitle(paste(name,count.df$variable[1])) +
      scale_x_continuous(trans='log10') + 
      scale_linetype_manual(values=rep(c('solid', 'dashed','dotted'),6))
    return(g)
    #print(g)
    #return(NULL)
  }
  
  plotviolin <- function(count.df,name){
    axislab = unique(count.df$filt)
    col1=brewer.pal(8, "Set3")[-2] 
    col2=c(col1,brewer.pal(8,"Set2")[3:6])
    v = ggplot(count.df, aes(x=filt, y=value)) +
      ggtitle(paste(name,count.df$variable[1])) +
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.background = element_blank(),legend.text=element_text(size=rel(1.5)),
            legend.title=element_blank(), axis.text=element_text(size=10),
            axis.title.x=element_blank(),axis.title.y=element_blank(),
            axis.text.x=element_text(angle=45,hjust=1),
            plot.title = element_text(size = 12, face = "bold")) +
      geom_violin(aes(fill=as.factor(filt))) +  
      scale_fill_manual(values = c("#00AFBB", "#FC4E07")) + 
      geom_boxplot(width=.1) +
      #labs(colour = n, y=m) +
      #geom_jitter(height = 0, width = 0.1, size = 0.1) +
      #scale_y_continuous(trans='log2') + 
      scale_x_discrete(limits = as.vector(axislab)) 
    return(v)
    #print(v)
    #return(NULL)
  }
  
  Runplots <- function(x,name){
    df.m %>% dplyr::filter(variable == x) -> count.df
    df2.m %>% dplyr::filter(variable == x) -> count2.df
    qc.df <- array(0,dim=c(0,4))
    qc.df <- rbind(qc.df,count2.df,count.df)
    if(FALSE){
      gg <- plothist(qc.df,name)}
    else{
      gg <- plotviolin(qc.df,name)
    }
  }
  
  RunScatter <- function(x,name){
    x <- as.character(x)
    scplot.m = so@meta.data %>% dplyr::select("nCount_RNA",x) %>% dplyr::mutate(filt = "filt")
    scplot2.m = so.nf@meta.data %>% dplyr::select("nCount_RNA",x) %>% dplyr::mutate(filt = "raw") 
    sc.plot.all = rbind(scplot2.m,scplot.m)
    g=ggplot(sc.plot.all,aes_string(x="nCount_RNA",y=x,color="filt")) + 
      geom_point(size = 0.5) + 
      theme_classic() +
      ggtitle(paste(name)) 
    #print(g)
    #return(NULL)
    return(g)
  }
  
  df.m <- melt(so@meta.data)
  df.m$filt <- "filt"
  df.m$filt <- as.factor(df.m$filt)
  df2.m <- melt(so.nf@meta.data)
  df2.m$filt <- "raw"
  df2.m$filt <- as.factor(df2.m$filt)
  
  v <- unique(df.m$variable)
  grob.list <- lapply(v,function(x){Runplots(x,so@project.name)})
  grob2.list <- lapply(v,function(x){RunScatter(x, so@project.name)})
  grob.all <- arrangeGrob(grobs = grob.list, ncol = length(grob.list))
  grob2.all <- arrangeGrob(grobs = grob2.list, ncol = length(grob2.list))
  so2.list <- list(so,so.nf,grob.all,grob2.all)
  
  return(so2.list)
}

#Create Seurat Object from original H5, splitting to multiple ones as necessary.  For splitting H5's only RNA slot is expected and supported.

if(Split_H5 == TRUE){
  i = 1
  if (class(obj.list[[i]]) == "dgCMatrix"){
    so.orig.nf <- CreateSeuratObject(counts = obj.list[[i]], assay = "RNA", project=names(obj.list)[[i]], min.cells = mincells)
  } else {
    so.orig.nf <- CreateSeuratObject(counts = obj.list[[i]][1]$`Gene Expression`, assay = "RNA", project=names(obj.list)[[i]], min.cells = mincells)
  }
  so.orig.nf <- SplitObject(so.orig.nf, split.by = "ident")
} else {
  so.orig.nf <- list()
  for(i in seq_along(names(obj.list))){
    if (class(obj.list[[i]]) == "dgCMatrix"){
      so.orig.nf[[i]] <- CreateSeuratObject(counts = obj.list[[i]], assay = "RNA", project=names(obj.list)[[i]], min.cells = mincells)
    } else {
      k = names(obj.list[[i]])
      for(j in 1:length(k)){
        if(names(obj.list[[i]][j]) == "Gene Expression"){
          so.orig.nf[[i]] <- CreateSeuratObject(counts = obj.list[[i]][k][[j]], assay = "RNA", project=names(obj.list)[[i]], min.cells = mincells)
        } else if(names(obj.list[[i]][j]) == "Antibody Capture"){
          Protein = rownames(obj.list[[i]][k][[j]])[!grepl("HTO*",rownames(obj.list[[i]][k][[j]]))]
          HTO = rownames(obj.list[[i]][k][[j]])[grepl("HTO*",rownames(obj.list[[i]][k][[j]]))]
          # For instances where there is only one antibody
          library(Matrix)
          
          protein_count <- as.matrix(t(obj.list[[i]][k][[j]][colnames(so.orig.nf[[i]])]))
          dummy_gene_mtx <- matrix(0, nrow = 20, ncol = ncol(protein_count))
          
          dummy_names <- paste("Dummy_gene", 1:20, sep= "_")
          protein_count <- rbind(protein_count, dummy_gene_mtx)
          
          rownames(protein_count) <- c("Cd25",dummy_names)
          
          # Sanity check - dummy gene summed expression should be zero
          
          so.orig.nf[[i]][["Protein"]] <- CreateAssayObject(protein_count)
          
          # Original code - does not work when there is only one cite seq protein
          #so.orig.nf[[i]][["Protein"]] <- CreateAssayObject(obj.list[[i]][k][[j]][colnames(so.orig.nf[[i]])])
          if(length(HTO)>0){
            so.orig.nf[[i]][['HTO']] <- CreateAssayObject(counts = obj.list[[i]][k][[j]][HTO, colnames(so.orig.nf[[i]])])}
        } else{
          print(paste(names(obj.list[[i]][j]),"found, not stored"))
        }
      }
    }
    names(so.orig.nf)[[i]] <- names(obj.list)[[i]]
  }
}


so.list <- lapply(seq_along(so.orig.nf), seurat_object)

so.f.list <- lapply(so.list,function(x) x[[1]])
names(so.f.list) <- unlist(lapply(so.list, function(x) as.character(Seurat::Idents(x[[1]])[1])))

so.nf.list <- lapply(so.list,function(x) x[[2]])
names(so.nf.list) <- unlist(lapply(so.list, function(x) as.character(Seurat::Idents(x[[1]])[1])))

so.final.list <- so.f.list

so.grobs.list <- lapply(so.list,function(x) x[[3]])
so.grobs2.list <- lapply(so.list,function(x) x[[4]])

cat("Final filtered samples:\n")
print(so.f.list)
cat("Final filtered sample names:\n")
print(names(so.f.list))   

imageType = "png"

## Set Image Size
imageWidth = min(1000*length(so.list[[1]][[3]]),15000)
imageHeight = min(1000*length(so.grobs.list)*2,24000)
dpi = 300
if (imageType == 'png') {
  png(
    filename=graphicsFile,
    width=imageWidth,
    height=imageHeight,
    units="px",
    pointsize=4,
    bg="white",
    res=dpi,
    type="cairo")
} else {
  library(svglite)
  svglite::svglite(
    file=graphicsFile,
    width=round(imageWidth/dpi,digits=2),
    height=round(imageHeight/dpi,digits=2),
    pointsize=1,
    bg="white")
}

#grid.arrange(grobs = so.grobs.list, nrow = length(so.grobs.list))
grobdat = list()
for(i in 1:length(so.grobs.list)){grobdat=append(grobdat,list(so.grobs.list[[i]])) }
for(i in 1:length(so.grobs2.list)){grobdat=append(grobdat,list(so.grobs2.list[[i]])) }

grid.arrange((arrangeGrob(grobs=grobdat,nrow=length(grobdat))),nrow=1)

cellcount.nf <- lapply(so.nf.list, function(x) dim(x)[2])
cellcount.f <- lapply(so.f.list, function(x) dim(x)[2])
sum.before <- sum(unlist(cellcount.nf))
sum.after <- sum(unlist(cellcount.f))
cat("\n\nTotal number of cells before filtering:", sum.before, "\n")
cat("Total number of cells after filtering: ", sum.after,"\n\n")
cat("Percentage cells remaining after filtering:", (sum.after/sum.before)*100,"\n")

rm(so.list)
rm(so.nf.list)
rm(so.f.list)

gc(full = TRUE)

output <- new.output()
output_fs <- output$fileSystem()
saveRDS(so.final.list, output_fs$get_path("seurat_object.rds", 'w'))