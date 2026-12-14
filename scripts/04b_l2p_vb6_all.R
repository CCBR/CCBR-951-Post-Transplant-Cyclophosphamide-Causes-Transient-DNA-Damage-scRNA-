library(here)
library("l2p")
library("l2psupp")
library("dplyr")
library("tidyr")
library("magrittr")
library("ggplot2")
library("stringr")
library("RCurl")
library("plyr")

## -------------------------------- ##
## User-Defined Template Parameters ##
## -------------------------------- ##

#Primary Inputs:
deg_table = read.csv(here::here("data", "inputs", "Vb6_limma_DEG_results.csv"))
colnames(deg_table) <- gsub("\\.","-",colnames(deg_table))

#Basic Parameters:
gene_names_column = "Gene"
species = tolower("Mouse")
collections_to_include = c("GO","REACTOME","KEGG","H")
select_by_rank = FALSE
top_pathways = 5
number_of_significant_events = 1

#Genelist selected by t-statistic rank parameters:
t_statistic_columns = c() 
select_top_percentage_of_genes = FALSE
select_top_genes = 500

#Genelist selected by fold-change and pval parameters:    
significance_columns = c("day7_ptcy_CD4-day7_pbs_CD4_pval","late_ptcy_CD4-late_pbs_CD4_pval","day7_ptcy_Treg-day7_pbs_Treg_pval","late_ptcy_Treg-late_pbs_Treg_pval") 
significance_threshold = 0.05
fold_change_columns = c("day7_ptcy_CD4-day7_pbs_CD4_logFC","late_ptcy_CD4-late_pbs_CD4_logFC","day7_ptcy_Treg-day7_pbs_Treg_logFC","late_ptcy_Treg-late_pbs_Treg_logFC")
fold_change_threshold = 1

#Visual Parameters:
plot_bubble_size = "pval"
plot_bubble_color = "enrichment_score"
pathway_axis_label_max_length = 75
pathway_axis_label_font_size = 25

#Advanced Parameters:
use_built_in_gene_universe = FALSE
minimum_pathway_hit_count = 5 
pathway_size_limit = 500
p_value_limit = 0.05
use_fdr_for_significance = FALSE

irrelevant_paths <- read.csv(here::here("data", "inputs", "irrelevant_paths.csv"))
l2p_multi_80_sigpaths <- read.csv(here::here("data", "inputs", "l2p_multi_80_sigpaths.csv"))

keep_paths <- unique(irrelevant_paths$keep[!is.na(irrelevant_paths$keep)])
full_paths <- unique(l2p_multi_80_sigpaths$pathway_name)
# pathways_to_remove <- c(setdiff(full_paths, keep_paths), "regulation of lymphocyte activation", "positive regulation of leukocyte activation",
#                         "positive regulation of cell-cell adhesion",
#                         "regulation of mononuclear cell proliferation",
#                         "phospholipid metabolic process",
#                         "phospholipid biosynthetic process",
#                         "glycerolipid biosynthetic process",
#                         "protein localization to plasma membrane",
#                         "protein localization to membrane",
#                         "hydrolase activity, acting on glycosyl bonds")
pathways_to_remove <- c()
rename_groups = c("Day7_CD4","Day21_CD4","Day7_Treg","Day21_Treg")


return_org_genes <- function(l2pout){
  l2pgenes <- as.list(l2pout$hits)
  l2pgenes <- lapply(l2pgenes, function(x) unlist(strsplit(x," ")))
  l2pgenesnew <- lapply(l2pgenes,function(a) o2o(a,"human",species))
  l2pout$orig_genes <- l2pgenesnew
  l2pout$orig_genes <- sapply(l2pout$orig_genes, paste, collapse=' ')
  l2pout %>% arrange(pval) -> l2pout
  return(l2pout)
}

return_orig_genes <- function(l2pout, new_gene_names){
  l2pgenes <- as.list(l2pout$hits)
  l2pgenes <- lapply(l2pgenes, function(x) unlist(strsplit(x," ")))
  l2pgenesorig <- lapply(l2pgenes,function(a) names(new_gene_names[a]))
  l2pout$orig_genes <- l2pgenesorig
  l2pout$orig_genes <- sapply(l2pout$orig_genes, paste, collapse=' ')
  l2pout %>% arrange(pval) -> l2pout
  return(l2pout)
}

run_l2p <- function(genes_to_include) {   
  genes_to_include <- as.vector(unique(unlist(genes_to_include)))
  
  if(species == "human"){
    new_gene_names <- sapply(genes_to_include, function(x) updategenes(x, trust=1))
    
    #Print out genes in genelist that are updated:
    updated_genes_idx <- sapply(seq_along(new_gene_names), function(i) names(new_gene_names)[i] != new_gene_names[[i]])
    updated_genes <- new_gene_names[updated_genes_idx]
    updated_genes_num <- sum(updated_genes_idx)
    
    print(paste("Number of updated genes:",updated_genes_num))
    
    cat("Original:Updated\n")
    print(sapply(seq_along(updated_genes), function(i) print(paste0(names(updated_genes)[i],":",updated_genes[i]))))
    
    #Set up genelist and gene universe using updated genes
    genes_to_include <- as.character(new_gene_names)
    gene_universe <- updategenes(gene_universe,trust=1)
    lastgene <- names(tail(new_gene_names,1))
    
    # genes_to_include <- updategenes(genes_to_include,trust=1) 
    # genes_universe <- updategenes(genes_universe,trust=1)
  }
  
  if (species != "human") {
    #Get homologs for genelist:
    orth_genes <- sapply(genes_to_include, function(x) o2o(x, species,"human")[1])
    no_orth <- names(orth_genes[unlist(lapply(orth_genes, function(x) is.na(x)))])
    orth <- orth_genes[unlist(lapply(orth_genes, function(x) !is.na(x)))]
    
    #Print out numbers of genes with homologs in genelist:
    num_no_orth <- length(no_orth)
    perc_num_no_orth <- formatC((length(no_orth)/length(genes_to_include))*100,digits=2,format="f")
    num_orth <- length(orth)
    perc_num_orth <- formatC((length(orth)/length(genes_to_include))*100,digits=2,format="f")
    
    cat(paste("\n\nNumber of genes in the genelist without a homologue:",num_no_orth,", Percentage:",perc_num_no_orth,"%\n"))
    print(no_orth)
    
    cat(paste("\n\nNumber of genes in the genelist with a homologue:",num_orth,",Percentage:",perc_num_orth,"%\n"))
    cat("\nGene:Homolog\n")
    print(sapply(seq_along(orth), function(i) paste0(names(orth)[i],":",orth[i])))
    
    #Set up genelist using gene homologs
    lastgene <- names(tail(orth,1))
    genes_to_include <- as.character(unlist(orth))
    
    #Get homologs for gene universe:
    orth_gene_universe <- sapply(gene_universe, function(x) o2o(x, species,"human")[1])
    no_orth_gu <- names(orth_gene_universe[unlist(lapply(orth_gene_universe, function(x) is.na(x)))])
    orth_gu <- orth_gene_universe[unlist(lapply(orth_gene_universe, function(x) !is.na(x)))]
    
    gene_universe <- as.character(unlist(orth_gu))
    
    #Print out numbers of genes with homologs in genelist:
    num_no_orth <- length(no_orth_gu)
    num_orth <- length(orth_gu)
    cat(paste("\n\nNumber of genes in the gene universe without a homologue:",num_no_orth,"\n"))
    #print(no_orth_gu)
    cat(paste("Number of genes in the gene universe with a homologue:",num_orth,"\n"))
    #print(gene_universe)
    
    #genes_to_include <- o2o(genes_to_include,species,"human")
    #genes_universe <- o2o(unique(genes_universe),species,"human")
  }
  
  if (use_built_in_gene_universe == TRUE) {
    x <- l2p(genes_to_include, categories=collections_to_include)
    print("Using built-in gene universe.")
  } else {
    x <- l2p(genes_to_include, categories=collections_to_include, universe=gene_universe)
  }
  
  if (species != "human"){
    x <- as.data.frame(return_org_genes(x))
  } else {
    x <- as.data.frame(return_orig_genes(x, new_gene_names))
  }
  
  return(x)
}


genelists <- list()
lists <- list()
if(select_by_rank == TRUE){
  compnum <- length(t_statistic_columns)
  groups <- gsub("_tstat","",t_statistic_columns)
  for (i in 1:compnum){
    deg_table %>% dplyr::select(.data[[gene_names_column]],.data[[t_statistic_columns[i]]]) -> genesmat
    if(select_top_percentage_of_genes == TRUE){
      numselect <- ceiling(0.1*dim(deg_table)[1])
    } else {
      numselect <- select_top_genes
    }
    genesmat %>% dplyr::filter(!is.na(.data[[t_statistic_columns[i]]])) %>% dplyr::arrange(desc(.data[[t_statistic_columns[i]]])) -> genesmat
    genesmat %>% head(numselect) %>% pull(.data[[gene_names_column]]) -> lists[[1]]
    genesmat %>% dplyr::filter(!is.na(.data[[t_statistic_columns[i]]])) %>% dplyr::arrange(.data[[t_statistic_columns[i]]]) -> genesmat
    genesmat %>% head(numselect) %>% pull(.data[[gene_names_column]]) -> lists[[2]]   
    genelists[[i]] <- list(lists[[1]],lists[[2]])
  } 
} else {
  compnum <- length(fold_change_columns)
  if(sum(grepl("logFC|avg_log2FC",fold_change_columns)) == compnum){
    groups <- gsub("_logFC|avg_log2FC_","",fold_change_columns)
    for (i in 1:compnum){
      deg_table %>% dplyr::select(.data[[gene_names_column]],.data[[fold_change_columns[i]]],.data[[significance_columns[i]]]) -> genesmat
      logFC_threshold <- log2(fold_change_threshold) #Upregulated genes
      genesmat %>% dplyr::arrange(.data[[significance_columns[i]]]) %>% dplyr::filter(.data[[significance_columns[i]]] <= significance_threshold & .data[[fold_change_columns[i]]] >= logFC_threshold) %>% pull(gene_names_column) -> lists[[1]]
      logFC_threshold <- -1*log2(fold_change_threshold) #Downregulated genes
      genesmat %>% dplyr::arrange(.data[[significance_columns[i]]]) %>% dplyr::filter(.data[[significance_columns[i]]] <= significance_threshold & .data[[fold_change_columns[i]]] <= logFC_threshold) %>% pull(gene_names_column) -> lists[[2]]
      genelists[[i]] <- list(lists[[1]],lists[[2]])
    }
  } else {
    groups <- gsub("_FC","",fold_change_columns) 
    for (i in 1:compnum){
      deg_table %>% dplyr::select(.data[[gene_names_column]],.data[[fold_change_columns[i]]],.data[[significance_columns[i]]]) -> genesmat
      genesmat %>% dplyr::arrange(.data[[significance_columns[i]]]) %>% dplyr::filter(.data[[significance_columns[i]]] <= significance_threshold & .data[[fold_change_columns[i]]] >= fold_change_threshold) %>% pull(gene_names_column) -> lists[[1]]
      genesmat %>% dplyr::arrange(.data[[significance_columns[i]]]) %>% dplyr::filter(.data[[significance_columns[i]]] <= significance_threshold & .data[[fold_change_columns[i]]] <= -1*fold_change_threshold) %>% pull(gene_names_column) -> lists[[2]]
      genelists[[i]] <- list(lists[[1]],lists[[2]])
    } 
  }
}

names(genelists) <- groups 

#Error messaging for low number of genes in genelist:
genelengths <- lapply(genelists, function(x) lapply(x, length))
genelistnums <- unlist(lapply(genelengths, function(x) lapply(x, function(x) x[1])))
names(genelistnums) <- gsub("1$","_upregulated",names(genelistnums))
names(genelistnums) <- gsub("2$","_downregulated",names(genelistnums))
lowgenenums <- names(genelistnums)[genelistnums < 100]
if(sum(genelistnums < 100) > 0){
  warning(sprintf("The size of these genelists are below a desired size threshold of 100: Try loosening the criteria for p-values up to 0.15 and/or fold change to 1.2"))
  print(lowgenenums) 
}

reg.table <- list()
for(i in 1:length(genelists)){
  genesize <- lapply(genelists[[i]],function(x) length(x))
  lastgene <- lapply(genelists[[i]],function(x) tail(x,1))
  if(is.null(fold_change_columns[i])){
    coln <- colnames(deg_table)
    #colidx <- coln[grep(groups[i],coln)]
    #FCcol <- colidx[grep("_FC",colidx)]
    FCcol <- paste0(groups[i],"_FC")
  } else {
    FCcol <- fold_change_columns[i]            
  }
  if(is.null(significance_columns[i])){
    coln <- colnames(deg_table)
    #colidx <- coln[grep(groups[i],coln)]
    #pvalcol <- colidx[grep("_pval",colidx)]
    pvalcol <- paste0(groups[i],"_pval")
  } else {
    pvalcol <- significance_columns[i]         
  }
  
  deg_table %>% dplyr::select(.data[[gene_names_column]],.data[[FCcol]],.data[[pvalcol]]) %>% mutate(Group = names(genelists)[i]) %>% mutate(Direction = "Upregulated") %>% mutate(Listsize = genesize[[1]]) %>% dplyr::filter(.data[[gene_names_column]] == lastgene[1]) -> upreggene
  deg_table %>% dplyr::select(.data[[gene_names_column]],.data[[FCcol]],.data[[pvalcol]]) %>% mutate(Group = names(genelists)[i]) %>% mutate(Direction = "Downregulated") %>% mutate(Listsize = genesize[[2]]) %>% dplyr::filter(.data[[gene_names_column]] == lastgene[2]) -> downreggene
  reg.table[[i]] <- rbind(upreggene,downreggene)
  colnames(reg.table[[i]]) <- c("Last_Gene_in_list","FC","pval or adjpval","Group","Direction","Listsize")
}

combined_table <- bind_rows(reg.table)
cat("Check for significance of selected genelists:\n\n")
print(combined_table)
gene_universe = as.vector(unique(unlist(deg_table[gene_names_column])))

l2presults <- list()
for (i in 1:length(genelists)){
  l2presults[[i]] <- lapply(genelists[[i]], function(x) {run_l2p(x)})
}

#Error messaging for zero significant pathway results:
names(l2presults) <- groups
l2plength <- lapply(l2presults, function(x) lapply(x, dim))
l2poutpaths <- unlist(lapply(l2plength, function(x) lapply(x, function(x) x[1])))
names(l2poutpaths) <- gsub("1$","_upregulated",names(l2poutpaths))
names(l2poutpaths) <- gsub("2$","_downregulated",names(l2poutpaths))
nopaths <- names(l2poutpaths)[l2poutpaths== 0]

if(sum(l2poutpaths == 0) > 0){
  stop(sprintf("ERROR: At least one of the l2p results shows no significant pathways, probably because of too few genes in genelist: %s", nopaths)) 
}

colname = unlist(names(genelists))
pathlist <- list()

for (i in 1:length(l2presults)){
  paths <- list()
  if(use_fdr_for_significance == TRUE){
    paths <- lapply(l2presults[[i]], function(x) {x %>%
        dplyr::filter(number_hits > minimum_pathway_hit_count) %>%
        dplyr::filter(fdr < p_value_limit) %>%
        head(top_pathways) %>% dplyr::select(pathway_name)})    
  } else {
    paths <- lapply(l2presults[[i]], function(x) {x %>%
        dplyr::filter(number_hits > minimum_pathway_hit_count) %>%
        dplyr::filter(pval < p_value_limit) %>%
        head(top_pathways) %>% dplyr::select(pathway_name)})
  }
  pathlist[[i]] <- unlist(lapply(paths,function(x) {unlist(x, use.names=FALSE)}))
}

path.all <-  data.frame(pathwayname = unlist(pathlist))

path.all %>% group_by(pathwayname) %>% 
  tally() %>% 
  arrange(dplyr::desc(n)) %>% 
  dplyr::filter(n>=number_of_significant_events) %>% 
  dplyr::pull(pathwayname) -> path.select

# Force-include specific pathways of interest even if they fall outside the
# top_pathways ranking cutoff in every genelist, as long as they were
# nominally significant (pval < p_value_limit, hits > minimum_pathway_hit_count)
# in at least one comparison.
required_pathways <- c(
  "HALLMARK DNA REPAIR",
  "POSITIVE REGULATION OF T CELL ACTIVATION",
  "POSITIVE REGULATION OF LEUKOCYTE CELL-CELL ADHESION",
  "REGULATION OF LYMPHOCYTE PROLIFERATION",
  "CYTOKINE-CYTOKINE RECEPTOR INTERACTION",
  "HALLMARK IL2 STAT5 SIGNALING",
  "HALLMARK TNFA SIGNALING VIA NFKB",
  "POSITIVE REGULATION OF INTERFERON-GAMMA PRODUCTION",
  "GLYCEROPHOSPHOLIPID METABOLIC PROCESS",
  "REGULATION OF CELL KILLING",
  "ESTABLISHMENT OF PROTEIN LOCALIZATION TO PLASMA MEMBRANE",
  "PROTEIN COMPLEX LOCALIZATION",
  "AUTODEGRADATION OF CDH1 BY CDH1:APC/C",
  "HYDROLASE ACTIVITY, HYDROLYZING O-GLYCOSYL COMPOUNDS"
)
normalize_pathway_name <- function(x) toupper(gsub("_", " ", x))

all_pathway_names <- unique(unlist(lapply(l2presults, function(grp) {
  unlist(lapply(grp, function(x) x$pathway_name))
})))
required_matches <- all_pathway_names[normalize_pathway_name(all_pathway_names) %in% required_pathways]
missing_required <- setdiff(required_pathways, normalize_pathway_name(required_matches))
if (length(missing_required) > 0) {
  warning(sprintf("These required pathways were not found in any l2p results at all: %s",
                   paste(missing_required, collapse = ", ")))
}
path.select <- union(path.select, required_matches)

pathmerge <- list()
for (i in 1:length(l2presults)){
  pathselect <- list()
  pathselect <- lapply(l2presults[[i]], function(x) {
    dplyr::filter(x, pathway_name %in% path.select) %>% 
      mutate(total = number_hits + number_misses) %>%  
      dplyr::distinct(pathway_name, .keep_all = TRUE) %>% 
      dplyr::filter(total < pathway_size_limit) %>%
      dplyr::mutate(percent_gene_hits_per_pathway = percent_gene_hits_per_pathway) %>%
      dplyr::select(pathway_name,pathway_id,category,enrichment_score,number_hits,total,percent_gene_hits_per_pathway,pval,fdr,hits,orig_genes) 
  })                              
  
  pathselect.merge <- merge(pathselect[[1]],pathselect[[2]],by="pathway_name",all=TRUE) %>% 
    dplyr::mutate_if(is.numeric, tidyr::replace_na, 0) %>%
    dplyr::mutate(net_enrichment_score = enrichment_score.x-enrichment_score.y) %>% 
    dplyr::mutate(net_number_hits = number_hits.x - number_hits.y) %>%
    dplyr::mutate(enrichment_score = case_when(net_enrichment_score>0 ~enrichment_score.x,
                                               net_enrichment_score < 0 ~ -1*enrichment_score.y,TRUE ~ 0)) %>% 
    dplyr::mutate(categ = case_when(net_enrichment_score > 0 ~category.x,
                                    net_enrichment_score < 0 ~category.y, TRUE ~ "NA")) %>%
    dplyr::mutate(number_hits = case_when(net_enrichment_score > 0 ~number_hits.x,
                                          net_enrichment_score < 0 ~ number_hits.y, TRUE ~ as.integer(0))) %>%
    dplyr::mutate(percent_gene_hits_per_pathway = case_when(net_enrichment_score > 0 ~percent_gene_hits_per_pathway.x,
                                                            net_enrichment_score < 0 ~ -1*percent_gene_hits_per_pathway.y, TRUE ~ 0)) %>%
    dplyr::mutate(pval = case_when(net_enrichment_score > 0 ~pval.x,
                                   net_enrichment_score < 0 ~ pval.y, 
                                   TRUE ~ 0)) %>%
    dplyr::mutate(fdr = case_when(net_enrichment_score > 0 ~fdr.x,
                                  net_enrichment_score < 0 ~ fdr.y,
                                  TRUE ~ 0)) %>%
    dplyr::mutate(genes = case_when(net_enrichment_score > 0 ~hits.x,
                                    net_enrichment_score < 0 ~hits.y)) %>%
    dplyr::mutate(orig_genes = case_when(net_enrichment_score > 0 ~orig_genes.x,
                                         net_enrichment_score < 0 ~orig_genes.y)) %>%
    dplyr::mutate(pathway_id = case_when(net_enrichment_score > 0 ~pathway_id.x,
                                         net_enrichment_score < 0 ~pathway_id.y)) %>%
    dplyr::mutate(group=colname[i])
  pathmerge[[i]] <- pathselect.merge
}


pathall <- bind_rows(pathmerge) %>% select(pathway_name,pathway_id,categ,number_hits, percent_gene_hits_per_pathway,enrichment_score,pval,fdr,net_number_hits,net_enrichment_score,genes,orig_genes,group) %>% arrange(pval)

if(select_by_rank == TRUE){
  grouplevel <- gsub("_tstat","",t_statistic_columns)
} else {
  grouplevel <- gsub("_FC|_logFC|avg_log2FC_","",fold_change_columns)
}
pathall$group <- factor(pathall$group,levels=grouplevel)
pathall %>% dplyr::filter(!pathway_name %in% pathways_to_remove) -> pathall
if(length(rename_groups)>0){
  names(rename_groups) <- grouplevel
  pathall$group <- rename_groups[pathall$group]
  pathall$group <- factor(pathall$group,levels=rename_groups)
}

pathall2 <- pathall
pathall2$pathway_name2 <- str_to_upper(pathall2$pathway_name)
pathall2$pathway_name2 <- gsub("_"," ",pathall2$pathway_name2)
pathall2 %>% dplyr::mutate(pathway_name2 = stringr::str_wrap(pathway_name2,pathway_axis_label_max_length)) -> pathall2

col1 <- sym(plot_bubble_size)
col2 <- sym(plot_bubble_color)

# specify custom order
# custom_order <- c(
#   "HALLMARK DNA REPAIR",
#   "POSITIVE REGULATION OF T CELL ACTIVATION",
#   "POSITIVE REGULATION OF LEUKOCYTE CELL-CELL ADHESION",
#   "REGULATION OF LYMPHOCYTE PROLIFERATION",
#   "CYTOKINE-CYTOKINE RECEPTOR INTERACTION",
#   "HALLMARK IL2 STAT5 SIGNALING",
#   "HALLMARK TNFA SIGNALING VIA NFKB",
#   "POSITIVE REGULATION OF INTERFERON-GAMMA PRODUCTION",
#   "GLYCEROPHOSPHOLIPID METABOLIC PROCESS",
#   "REGULATION OF CELL KILLING",
#   "ESTABLISHMENT OF PROTEIN LOCALIZATION TO PLASMA MEMBRANE",
#   "PROTEIN COMPLEX LOCALIZATION",
#   "AUTODEGRADATION OF CDH1 BY CDH1:APC/C",
#   "HYDROLASE ACTIVITY, HYDROLYZING O-GLYCOSYL COMPOUNDS"
# )

custom_order <- c()

#pathall2$pathway_name2 <- factor(pathall2$pathway_name2, levels = rev(custom_order))
pathall2 <- na.omit(pathall2)

maxabscore <- max(abs(range(pathall2[[plot_bubble_color]])))
maxscore = maxabscore
minscore = -1*maxabscore

if(plot_bubble_size %in% c("pval","fdr")){
  g <- ggplot(pathall2, aes(x = group, y = pathway_name2, size = -log10(!!col1), colour = !!col2)) + 
    geom_point() +
    scale_size_continuous(range = c(1,50)) +
    theme_classic() + 
    ylab("Pathways") +
    scale_colour_gradient2(limits=c(minscore, maxscore),midpoint = 0,low="darkblue",mid="grey", high="tomato",oob = scales::squish) +
    scale_size(range = c(0, 10)) +
    scale_x_discrete(expand = c(0.1, 0.7)) +
    scale_y_discrete(expand = c(0.05, 0.05)) +
    coord_cartesian(clip = "off") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = pathway_axis_label_font_size, colour = "black"),
          axis.text.y = element_text(colour="black", size = pathway_axis_label_font_size),
          axis.title = element_text(size = pathway_axis_label_font_size),
          plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "mm"))
} else {  
  g <- ggplot(pathall2, aes(x = group, y = reorder(pathway_name2,enrichment_score), size = !!col1, colour = !!col2)) + 
    geom_point() +
    scale_size_continuous(range = c(1,50)) +
    theme_classic() + 
    ylab("Pathways") +
    scale_colour_gradient2(limits=c(minscore, maxscore),midpoint = 0,low="darkblue",mid="grey", high="tomato",oob = scales::squish) +
    scale_size(range = c(0, 10)) +
    scale_x_discrete(expand = c(0.1, 0.7)) +
    scale_y_discrete(expand = c(0.05, 0.05)) +
    coord_cartesian(clip = "off") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = pathway_axis_label_font_size, colour = "black"),
          axis.text.y = element_text(colour="black", size = pathway_axis_label_font_size),
          axis.title = element_text(size = pathway_axis_label_font_size),
          plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "mm"))
} 

#print(g)
#return(pathall)
ggsave(here::here("results", "figures", "ccbr951_vb6_l2p_all.png"),g,dpi = 800, width = 25, height = 26)



