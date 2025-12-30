#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(BiocParallel)
  library(FRASER)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
})

## ------------------------ CPU / parallel control ------------------------
## You will set these outside the script, e.g.:
## export FRASER_NCORES=12
## export OMP_NUM_THREADS=1
## export OPENBLAS_NUM_THREADS=1
## export MKL_NUM_THREADS=1

n_cores <- as.integer(Sys.getenv("FRASER_NCORES", "12"))
if (is.na(n_cores) || n_cores < 1) n_cores <- 1

# data.table threading (fread/merge/etc.)
data.table::setDTthreads(n_cores)

# Prefer MulticoreParam on Linux to avoid SOCK/port issues
bp <- if (n_cores == 1) BiocParallel::SerialParam() else BiocParallel::MulticoreParam(workers = n_cores)
BiocParallel::register(bp, default = TRUE)

## Helper: call function with BPPARAM only if supported (keeps compatibility across versions)
call_with_bp <- function(fun, ...) {
  fmls <- names(formals(fun))
  if (!is.null(fmls) && "BPPARAM" %in% fmls) {
    fun(..., BPPARAM = bp)
  } else {
    fun(...)
  }
}

## ------------------------ args ------------------------
args <- commandArgs(trailingOnly = TRUE)
junction_path     <- args[1]
junctionsite_path <- args[2]
subread_path      <- args[3]
temp_file_path    <- args[4]
output_path       <- args[5]

## ------------------------ read external matrices ------------------------
subread <- fread(subread_path, skip = 1)
subread <- subread[, -c(1:6)]

modify_column_names <- function(names) {
  names <- basename(names)
  split_names <- sapply(strsplit(names, "\\."), `[`, 1)
  paste0("p_", split_names)
}
colnames(subread) <- modify_column_names(colnames(subread))
sampleTable <- data.frame(sampleID = colnames(subread))

junctionCts <- fread(junction_path)

spliceSiteCts <- fread(junctionsite_path)
spliceSiteCts <- cbind(spliceSiteCts, subread)

## ------------------------ start fraser process ------------------------
fds <- FraserDataSet(
  colData     = sampleTable,
  junctions    = junctionCts,
  spliceSites  = spliceSiteCts,
  workingDir   = temp_file_path
)

# explicit parallel param (when supported)
fds <- call_with_bp(calculatePSIValues, fds)
fds <- call_with_bp(filterExpressionAndVariability, fds, minDeltaPsi = 0.0, filter = FALSE)

fds <- fds[mcols(fds, type = "j")[, "passed"], ]

# FRASER 2.0 style (your code)
fds <- call_with_bp(FRASER, fds, q = c(jaccard = 3))

txdb  <- TxDb.Hsapiens.UCSC.hg38.knownGene
orgDb <- org.Hs.eg.db

annotateRangesCustom <- function(fds, feature="SYMBOL",
                                 featureName="hgnc_symbol", keytype="ENTREZID",
                                 txdb=NULL, orgDb=NULL, filter=list()){

  gr <- rowRanges(fds, type="theta")

  anno <- genes(txdb, single.strand.genes.only = FALSE)
  tmp  <- as.data.table(select(orgDb, keys=mcols(anno)[,"gene_id"],
                               columns=c(feature, names(filter)), keytype=keytype))

  tmp[, include := TRUE]
  if(!is.null(filter) & length(filter) > 0 & !is.null(names(filter))){
    for(n in names(filter)){
      stopifnot(n %in% colnames(tmp))
      tmp[!(get(n) %in% filter[[n]]), include := FALSE]
    }
  }

  tmp[, uniqueID := .GRP, by = keytype]
  tmp <- tmp[include == TRUE,]
  anno <- anno[tmp[, uniqueID]]
  mcols(anno)[[featureName]] <- tmp[, get(feature)]

  anno <- anno[!is.na(mcols(anno)[, featureName]),]
  anno <- anno[mcols(anno)[, featureName] != "",]
  if(any(strand(gr) == "*")){
    strand(anno) <- "*"
  }

  annos <- getAnnotationFeature(data = gr, featureName, anno)
  mcols(fds, type="theta")[[featureName]] <- annos

  fds <- annotateFeatureFromSpliceSite(fds, featureName)
  return(fds)
}

getAnnotationFeature <- function(data, feature, annotation){
  suppressWarnings(hits <- findOverlaps(data, annotation))

  featureDT <- data.table(
    from    = from(hits),
    feature = mcols(annotation[to(hits)])[[feature]]
  )
  missingValues <- setdiff(seq_along(data), unique(from(hits)))
  if(length(missingValues) > 0){
    featureDT <- rbind(featureDT, data.table(from = missingValues, feature = NA))
  }

  featureDT <- featureDT[, feature := paste(unique(feature), collapse = ";"), by = "from"]
  featureDT <- featureDT[!duplicated(featureDT),]
  featureDT[feature == "NA", feature := NA]

  return(featureDT[order(from), feature])
}

annotateFeatureFromSpliceSite <- function(fds, featureName){
  ssdt <- data.table(
    spliceSiteID = mcols(fds, type="theta")$spliceSiteID,
    genes        = mcols(fds, type="theta")[[featureName]]
  )
  junction_dt <- data.table(
    startID = mcols(fds, type="psi3")$startID,
    endID   = mcols(fds, type="psi3")$endID
  )
  junction_dt <- merge(junction_dt, ssdt, all.x = TRUE,
                       by.x = "startID", by.y = "spliceSiteID", sort = FALSE)
  setnames(junction_dt, "genes", "genes_donor")

  junction_dt <- merge(junction_dt, ssdt, all.x = TRUE,
                       by.x = "endID", by.y = "spliceSiteID", sort = FALSE)
  setnames(junction_dt, "genes", "genes_acceptor")

  junction_dt[, genes := paste(uniqueIgnoreNA(
    c(splitGenes(genes_donor), splitGenes(genes_acceptor))
  ), collapse = ";"), by = "startID,endID"]

  junction_dt[genes == "NA", genes := NA]
  mcols(fds, type="j")[[featureName]] <- junction_dt[, genes]
  return(fds)
}

uniqueIgnoreNA <- function(x){
  uniq <- unique(x)
  if(length(uniq) > 1) uniq <- uniq[!is.na(uniq)]
  return(uniq)
}

splitGenes <- function(x, sep=";"){
  return(unlist(strsplit(as.character(x), sep, fixed = TRUE)))
}

# 你原来用的是 annotateRanges(fds, GRCh=38)
fds <- annotateRanges(fds, GRCh = 38)

## ------------------------ generate result table ------------------------
res <- results(fds, padjCutoff = 1)
df  <- as.data.table(res)

df <- df[df[["pValue"]] < 0.05, ]

column_to_expand <- "hgncSymbol"
columns_for_by <- setdiff(names(df), column_to_expand)

df <- df[, .(
  hgncSymbol = unlist(tstrsplit(as.character(hgncSymbol), split=";", fixed=TRUE))
), by = columns_for_by]

write.table(df, output_path, row.names = FALSE, sep = "\t")
