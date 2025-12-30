library(FRASER)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
## version 1.99.1
args <- commandArgs(trailingOnly = TRUE)
junction_path <- args[1]
junctionsite_path <- args[2]
subread_path <- args[3]
temp_file_path <- args[4]
output_path <- args[5]

#junction_path <- "/mnt/work/research/zhaosen/RNA-seq/nextflow/combined_junction.tsv"
#junctionsite_path <- "/mnt/work/research/zhaosen/RNA-seq/nextflow/junctionsite.tsv"
#subread_path <- "/mnt/work/research/zhaosen/RNA-seq/nextflow/test_case/subread_count.txt"
#run_ID <- "ed035ba1-20c4-492e-b593-4e54014e1c3b"
#temp_file_path <- "/mnt/work/research/zhaosen/RNA-seq/fraser/clinical/tempt"
#output_path <- "/mnt/work/research/zhaosen/RNA-seq/fraser/clinical/result.tsv"
## read external matrices
subread <- fread(subread_path,skip=1)
subread <- subread[, -c(1:6)]
modify_column_names <- function(names) {
  # Splitting each name and retaining the first element
  names <- basename(names)
  split_names <- sapply(strsplit(names, "\\."), `[`, 1)
  # Adding 'p_' prefix
  modified_names <- paste0("p_", split_names)
  return(modified_names)
}
colnames(subread) <- modify_column_names(colnames(subread))
sampleTable <- data.frame(sampleID=colnames(subread))
#case_ID <- gsub("-", ".",paste0("p_",run_ID))
junctionCts <- fread(junction_path)

###test the effect of sequencing depth
#junctionCts <- junctionCts[, (5:30) := lapply(.SD, function(x) if (is.numeric(x)) round(x / 3) else x), .SDcols = 5:30]
#junctionCts <- junctionCts[, (5:30) := lapply(.SD, function(x) ifelse(is.numeric(x) & x < 3, 0, x)), .SDcols = 5:30]
#subread[, (names(subread)) := lapply(.SD, function(x) if (is.numeric(x)) round(x / 3) else x)]
#subread[, (names(subread)) := lapply(.SD, function(x) ifelse(is.numeric(x) & x < 3, 0, x))]



#junctionCts <- junctionCts[seqnames == "chr21"]
spliceSiteCts <- fread(junctionsite_path)
spliceSiteCts <- cbind(spliceSiteCts,subread)
#spliceSiteCts <- spliceSiteCts[seqnames == "chr21"]




## start fraser process
fds <- FraserDataSet(colData=sampleTable, junctions=junctionCts,
                     spliceSites=spliceSiteCts, workingDir=temp_file_path)

fds <- calculatePSIValues(fds)
fds <- filterExpressionAndVariability(fds, minDeltaPsi=0.0, filter=FALSE)
fds <- fds[mcols(fds, type="j")[,"passed"],]
#fds <- filterExpressionAndVariability(fds, minExpressionInOneSample=10,quantile=0.75, quantileMinExpression=0,
#       minDeltaPsi=0.0,filterOnJaccard=FALSE, filter=TRUE)
#fds <- FRASER(fds, q=c(psi5=3, psi3=5, theta=2))

#fraser 2.0
fds <- FRASER(fds, q=c(jaccard=3))
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
orgDb <- org.Hs.eg.db
annotateRangesCustom <- function(fds, feature="SYMBOL", 
                    featureName="hgnc_symbol", keytype="ENTREZID",
                    txdb=NULL, orgDb=NULL, filter=list()){

    # get GRanges object with the splice sites which should be annotated
    gr <- rowRanges(fds, type="theta")
    
    # get the annotation to compare to
    anno <- genes(txdb,single.strand.genes.only=FALSE)
    tmp  <- as.data.table(select(orgDb, keys=mcols(anno)[,"gene_id"], 
                columns=c(feature, names(filter)), keytype=keytype))

    # filter genes as specified by user (e.g. only protein_coding)
    tmp[, include:=TRUE]
    if(!is.null(filter) & length(filter) > 0 & !is.null(names(filter))){
        for(n in names(filter)){
            stopifnot(n %in% colnames(tmp))
            tmp[!(get(n) %in% filter[[n]]), include:=FALSE]
        }
    }
    # add the new feature to the annotation
    tmp[, uniqueID := .GRP, by=keytype]
    tmp <- tmp[include == TRUE,]
    anno <- anno[tmp[,uniqueID]]
    mcols(anno)[[featureName]] <- tmp[,get(feature)]  
    # clean up of NA and "" ids
    anno <- anno[!is.na(mcols(anno)[,featureName]),]
    anno <- anno[mcols(anno)[,featureName] != "",]
    if(any(strand(gr) == "*")){
        strand(anno) <- "*"
    }
    # retrieve the feature of interest for the splice sites
    annos <- getAnnotationFeature(data=gr, featureName, anno)
    mcols(fds, type="theta")[[featureName]] <- annos
    # transfer annoated features for splice sites to junctions
    fds <- annotateFeatureFromSpliceSite(fds, featureName)
    return(fds)   
}

getAnnotationFeature <- function(data, feature, annotation){
    # find overlap with the query
    # suppress seqnames not in anothers object!
    # TODO: is there a nicer way to do this?
    suppressWarnings(hits <- findOverlaps(data, annotation))

    # find overlap and extract it
    featureDT <- data.table(
            from=from(hits),
            feature=mcols(annotation[to(hits)])[[feature]]
    )
    missingValues <- setdiff(seq_along(data), unique(from(hits)))
    if(length(missingValues) > 0){
        featureDT <- rbind(
                featureDT, data.table(from=missingValues, feature=NA)
        )
    }
    
    # extract only the feature and group them with a ";"
    featureDT <- featureDT[,feature:=paste(unique(feature), collapse = ";"),
                            by="from"]
    featureDT <- featureDT[!duplicated(featureDT),]
    featureDT[feature == "NA", feature:=NA]

    return(featureDT[order(from),feature])
}

annotateFeatureFromSpliceSite <- function(fds, featureName){
    ssdt <- data.table(spliceSiteID=mcols(fds, type="theta")$spliceSiteID,
                        genes=mcols(fds, type="theta")[[featureName]] 
    )
    junction_dt <- data.table(startID=mcols(fds, type="psi3")$startID,
                                endID=mcols(fds, type="psi3")$endID
    )
    junction_dt <- merge(junction_dt, ssdt, all.x=TRUE, 
                        by.x="startID", by.y="spliceSiteID", sort=FALSE)
    setnames(junction_dt, "genes", "genes_donor")
    junction_dt <- merge(junction_dt, ssdt, all.x=TRUE, 
                        by.x="endID", by.y="spliceSiteID", sort=FALSE)
    setnames(junction_dt, "genes", "genes_acceptor")
    
    junction_dt[,genes:=paste(uniqueIgnoreNA(
                    c(splitGenes(genes_donor), splitGenes(genes_acceptor))), 
                    collapse=";"),
                by="startID,endID"]
    junction_dt[genes == "NA", genes:=NA]
    mcols(fds, type="j")[[featureName]] <- junction_dt[,genes]
    return(fds)
}

uniqueIgnoreNA <- function(x){
    uniq <- unique(x)
    if(length(uniq) > 1) uniq <- uniq[!is.na(uniq)]
    return(uniq)
}

splitGenes <- function(x, sep=";"){
    return(unlist(strsplit(as.character(x), sep, fixed=TRUE)))
}

#fds <- annotateRangesCustom(fds, txdb=txdb, orgDb=orgDb)
fds <- annotateRanges(fds,GRCh=38)

## generate the result table
#res <- results(fds,padjCutoff=1)
res <- results(fds,padjCutoff=1)
#default delta cutoff is 0.1 
df = as.data.table(res)
# filter for p=0.05
df <- df[df[["pValue"]]<0.05,]
# expand columns
column_to_expand <- "hgncSymbol"
# Determine the columns for the 'by' argument
columns_for_by <- setdiff(names(df), column_to_expand)
# Separating and expanding the specified column, duplicating all other columns
df <- df[,.(hgncSymbol = unlist(tstrsplit(as.character(hgncSymbol),split=";",fixed = TRUE))), by = columns_for_by]

write.table(df,output_path,row.names = FALSE,sep="\t")