library(OUTRIDER)
#v1.17.2
## get args
args <- commandArgs(trailingOnly = TRUE)
reference_path <- args[1]
out_path <- args[2]
gtf_path <- args[3]
#sample_list_path <- args[4] ## sample list, select depending on sample type
#sample_list_path <- "/Users/zhaosen/Research/outrider/sample_list_test"
#case_ID <- "0a0a0953-ee20-4160-90e7-ef9159a56be8"
#read tables
#sampleTable <- read.csv(sample_list_path)
#read gencode
gencode <- fread(gtf_path,skip=6)
gencode <- gencode[V3 == "gene"]
setnames(gencode, names(gencode), c("chr","source","type","start","end","score","strand","phase","attributes") )
extract_attributes <- function(gtf_attributes, att_of_interest){
  att <- strsplit(gtf_attributes, "; ")
  att <- gsub("\"","",unlist(att))
  if(!is.null(unlist(strsplit(att[grep(att_of_interest, att)], " ")))){
    return( unlist(strsplit(att[grep(att_of_interest, att)], " "))[2])
  }else{
    return(NA)}
}
# this is how to, for example, extract the values for the attributes of interest (here: "gene_id")
gencode$gene_id <- unlist(lapply(gencode$attributes, extract_attributes, "gene_id"))
gencode$hgnc_id <- unlist(lapply(gencode$attributes, extract_attributes, "hgnc_id"))
gencode$hgncSymbol <- unlist(lapply(gencode$attributes, extract_attributes, "gene_name"))
gencode <- gencode[,c("gene_id","hgnc_id","hgncSymbol")]
gencode$hgnc_id <- gsub("HGNC:","",gencode$hgnc_id)

count_table <- read.csv(reference_path,sep="\t",header = TRUE,row.names = 1)
###test the effect of sequencing depth
#count_table[] <- lapply(count_table, function(x) if(is.numeric(x)) round(x / 60) else x)

sample_list <- data.frame(sampleID=colnames(count_table))
#write.csv(sample_list,"/Users/zhaosen/Research/outrider/sample_list.tsv")
## remove genes with expression of exact 0, changed to >=50 here
count_table <- count_table[rowSums(count_table)>=50,]

### outrider input
ods <- OutriderDataSet(countData=count_table, colData=sample_list)

### autoencoder
ods <- estimateSizeFactors(ods)
ods <- controlForConfounders(ods,iterations=5)

### fit model
ods <- fit(ods)
ods <- computePvalues(ods, alternative="two.sided", method="BY")
ods <- computeZscores(ods)
res <- results(ods,padjCutoff=1)
res$fc <- 2^(res$l2fc)
res <- merge(res, gencode, by.x = "geneID", by.y = "gene_id", all.x = TRUE)
#res <- res[res[["pValue"]]<0.05,]
res$sampleID <- gsub("^X", "", res$sampleID)
write.table(res,out_path,row.names = FALSE,sep="\t")