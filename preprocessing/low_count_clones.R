suppressMessages(library(dplyr))
suppressMessages(library(tidyverse))
suppressMessages(library(tibble))

input = CCBR_951_w_TCR

rename = TRUE
new_names = c("Day0_rep1_no_treatment","Day3_rep1_no_treatment","Day7_rep1_PBS","Day7_rep1_PTCy","Day21_rep1_PBS","Day21_rep1_PTCy","Day0_rep2_no_treatment","Day3_rep2_no_treatment","Day7_rep2_PBS","Day7_rep2_PTCy","Day21_rep2_PBS","Day21_rep2_PTCy")
if (class(input) =="RFilePaths") {
  subsetRegex = eval(parse(text=gsub('\\[\\]','c()','c("")')))
  input = input$value
  
  
  if (length(subsetRegex) > 0) {
    for (i in length(subsetRegex)) {
      input <- input[grepl(subsetRegex[[i]],input)]
    }
  }
  
  files = input[grepl("_filtered_contig_annotations.csv",input)]
  df <- read.table(files[[1]],header=TRUE,sep=',')    
  if(rename){
    name <- new_names[1]
  }else{
    name <-gsub("_filtered_contig_annotations.csv","",basename(files[[1]]))
    #name <-gsub("t","",name)
  }
  df$sample_name <- name
  
  
  #for some reason, these have to get read as logicals
  df$is_cell <- as.logical(df$is_cell)
  df$productive <- as.logical(df$productive)
  df$high_confidence <- as.logical(df$high_confidence)
  df$full_length <- as.logical(df$high_confidence)
  
  if (length(files)>1) {
    for (i in seq_along(files[2:length(files)])) {
      df2 <- read.table(files[[i+1]],header=TRUE,sep=',')
      if(rename){
        name2 <- new_names[i+1]
      }else{
        name2 <-gsub("_filtered_contig_annotations.csv","",basename(files[[i+1]]))
        #name2 <-gsub("t","",name2)
      }
      
      print(name2)
      df2$is_cell <- as.logical(df2$is_cell)
      df2$productive <- as.logical(df2$productive)
      df2$high_confidence <- as.logical(df2$high_confidence)
      df2$full_length <- as.logical(df2$high_confidence)
      df2$sample_name <- name2
      df = union_all(df,df2)
    }
  }
  
} else {
  df <- SparkR::collect(CCBR_951_w_TCR)
  df$sample_name <-gsub("_filtered_contig_annotations.csv","",basename(df$`_filePath`))
  
  # THIS BLOCK DOES NOT WORK WITH RENAMING
  if(rename){
    stop("Cannot rename existing data.frame at this time!")
  }
}

#for good house-keeping, we want to annotate barcodes 
#with samples if we have multiple samples, 
#and reformat cols to enforce the right naming/classes
if (length(unique(df$sample_name))>1) {
  df$Barcode <-paste(df$sample_name,"_",df$barcode,sep="")
  #10x outputs clonotype annotations but only on a per sample level, 
  #this means clonotype1 will be duplicated n times for n number of samples
  #We opt to preserve and summarize this just in case, while re-annotating clonotypes sample-wide
  df$vdj_clonotype_id <-paste(df$sample_name,"_",df$raw_clonotype_id,sep="")
} else {
  df$Barcode <- df$barcode
}
df$barcode <-NULL
df$`_filePath` <-NULL
df$is_cell <-NULL
df$productive <- as.logical(df$productive)
df$high_confidence <- as.logical(df$high_confidence)


#filter down to only high confidence, productive contigs with sequencable proteins
df <- df[which(df$high_confidence==T & df$cdr3!="None" & df$productive==T ),]

df$high_confidence <-NULL
df$productive <- NULL

#collapse beta reads
betaSeq <- df %>% 
  group_by(Barcode) %>%
  dplyr::filter(chain == "TRB") %>%
  summarise(cell_beta_seq_list = toString((unique(cdr3))),cell_beta_reads_list = toString(list(reads)),cell_unique_betas = n_distinct(c(cdr3)),cell_TRBV_list =toString(unique(v_gene)),cell_TRBJ_list =toString(unique(j_gene)))
#collapse beta reads
alphaSeq <- df %>% 
  group_by(Barcode) %>%
  dplyr::filter(chain == "TRA") %>%
  summarise(cell_alpha_seq_list = toString(unique(cdr3)),cell_alpha_reads_list = toString(list(reads)),cell_unique_alphas =n_distinct(c(cdr3)),cell_TRAV_list =paste(c(v_gene),collapse = ", "),cell_TRAJ_list =paste(c(j_gene),collapse = ", "))

outdf <- merge(betaSeq,alphaSeq,by = "Barcode")
#add marker columns for cells with multiple alpha or beta sequence
outdf <- outdf %>% 
  group_by(Barcode) %>%
  mutate(isPolyAlphaCell = if_else(cell_unique_alphas >1,TRUE,FALSE),isPolyBetaCell = if_else(cell_unique_betas >1,TRUE,FALSE))

#get the top beta sequence by read
topBetadf <- df %>% 
  group_by(Barcode) %>%
  dplyr::filter(chain == "TRB") %>%
  arrange(desc(reads)) %>%
  mutate(cell_top_beta = if_else((row_number()== 1L),cdr3,NULL),cell_TRBV = if_else((row_number()== 1L),v_gene,NULL),cell_TRBJ = if_else((row_number()== 1L),j_gene,NULL)) %>%
  dplyr::select(Barcode, cell_top_beta,cell_TRBV,cell_TRBJ) %>%
  fill(cell_top_beta,.direction = "updown") %>%
  fill(cell_TRBV,.direction = "updown") %>%
  fill(cell_TRBJ,.direction = "updown")

outdf <- merge(outdf,topBetadf,by = "Barcode")

#get top alpha
topAlphadf <- df %>% 
  group_by(Barcode) %>%
  dplyr::filter(chain == "TRA") %>%
  arrange(desc(reads)) %>%
  mutate(cell_top_alpha = if_else((row_number()== 1L),cdr3,NULL),cell_TRAV = if_else((row_number()== 1L),v_gene,NULL),cell_TRAJ = if_else((row_number()== 1L),j_gene,NULL)) %>%
  dplyr::select(Barcode, cell_top_alpha,cell_TRAV,cell_TRAJ) %>%
  fill(cell_top_alpha,.direction = "updown") %>%
  fill(cell_TRAV,.direction = "updown") %>%
  fill(cell_TRAJ,.direction = "updown")


outdf <- merge(outdf,topAlphadf,by = "Barcode") %>%
  dplyr::select(Barcode, everything()) %>%
  distinct()

df <- outdf

#reannotate clonotypes as distinct ab_pairs
df <- df %>% 
  mutate(ab_pair = paste(cell_top_alpha,cell_top_beta,sep="&"))

ab_pair_df <- df %>% 
  dplyr::select(ab_pair) %>% 
  distinct() %>%
  mutate(clonotype_id = paste("clonotype",row_number(),sep=""))

#merge this back into the data frame
df = merge(df,ab_pair_df, by = "ab_pair")

#summarize cell level data if you have not called Integrate TCR cluster template
colsToSummarize <- c("cell_top_alpha","cell_top_beta","clonotype_id","vdj_clonotype_id")
summarizeCutOff <- 100000

for (i in colsToSummarize) {
  col <- df[[i]]
  valCount <- length(unique(col))
  
  if ((valCount >=summarizeCutOff) & (!is.element(class(df[[i]][1]),c("numeric","integer")))) {
    freqVals <- as.data.frame(-sort(-table(col)))$col[1:summarizeCutOff]
    print(freqVals)
    summarized_col = list()
    count <- 0
    for (j in col) {
      print(j)
      print(paste("count is",count))
      
      if (is.na(j) || is.null(j) || (j =="None")) {
        count <- count + 1
        summarized_col[count] <- "NULLorNA"
        print("NULLorNA")
      } else if (j %in% freqVals){
        count <- count + 1
        summarized_col[count] <- j
        print("valid")
      } else {
        count <- count + 1
        summarized_col[count] <- "Other"
        print("Other")
      }
    }
    newName = paste("summarized_",i,sep="")
    df[[newName]] <-summarized_col
  }
  print("Passed all filters...")
}
df <- df %>% dplyr::select(Barcode,everything())
#end of if block



return(as.DataFrame(df))