#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(BiocParallel)
  library(FRASER)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

parse_args <- function(args) {
  out <- list()
  i <- 1L
  while (i <= length(args)) {
    a <- args[[i]]
    if (startsWith(a, "--")) {
      key <- sub("^--", "", a)
      if (i == length(args) || startsWith(args[[i + 1L]], "--")) {
        out[[key]] <- TRUE
        i <- i + 1L
      } else {
        out[[key]] <- args[[i + 1L]]
        i <- i + 2L
      }
    } else {
      out[[".pos"]] <- c(out[[".pos"]] %||% character(), a)
      i <- i + 1L
    }
  }
  out
}

parse_named_numeric <- function(s) {
  if (is.null(s) || identical(s, "") || isTRUE(s)) return(NULL)
  parts <- unlist(strsplit(s, ",", fixed = TRUE))
  parts <- parts[nzchar(parts)]
  kv <- strsplit(parts, "=", fixed = TRUE)
  nms <- vapply(kv, `[[`, character(1), 1)
  vals <- vapply(kv, function(x) as.numeric(x[[2]]), numeric(1))
  if (any(is.na(vals))) stop("[FATAL] q contains non-numeric value: ", s)
  setNames(vals, nms)
}

as_int <- function(x, default) {
  if (is.null(x) || identical(x, "") || isTRUE(x)) return(default)
  v <- suppressWarnings(as.integer(x))
  if (is.na(v)) default else v
}

as_num <- function(x, default) {
  if (is.null(x) || identical(x, "") || isTRUE(x)) return(default)
  v <- suppressWarnings(as.numeric(x))
  if (is.na(v)) default else v
}

as_chr <- function(x, default) {
  if (is.null(x) || identical(x, "") || isTRUE(x)) return(default)
  as.character(x)
}

as_bool <- function(x, default = FALSE) {
  if (is.null(x) || identical(x, "") || isTRUE(x)) return(default)
  s <- tolower(trimws(as.character(x)))
  if (s %in% c("true","t","1","yes","y")) return(TRUE)
  if (s %in% c("false","f","0","no","n")) return(FALSE)
  default
}

## ------------------------ CPU / parallel control ------------------------
n_cores <- as.integer(Sys.getenv("FRASER_NCORES", "12"))
if (is.na(n_cores) || n_cores < 1) n_cores <- 1
data.table::setDTthreads(n_cores)
bp <- if (n_cores == 1) BiocParallel::SerialParam() else BiocParallel::MulticoreParam(workers = n_cores)
BiocParallel::register(bp, default = TRUE)

call_with_bp <- function(fun, ...) {
  fmls <- names(formals(fun))
  if (!is.null(fmls) && "BPPARAM" %in% fmls) {
    fun(..., BPPARAM = bp)
  } else {
    fun(...)
  }
}

## ------------------------ args ------------------------
opt <- parse_args(commandArgs(trailingOnly = TRUE))

mode            <- as_chr(opt$mode, "cohort")  # cohort | nplus1
junction_path   <- opt$junctions
splicesite_path <- opt$splicesites
subread_path    <- opt$subread
sample_map_path <- opt$sample_map %||% NULL
work_dir        <- opt$workdir
out_path        <- opt$out

if (is.null(junction_path) || is.null(splicesite_path) || is.null(subread_path) ||
    is.null(work_dir) || is.null(out_path)) {
  stop(paste(
    "Usage:\n",
    "  Rscript fraser_run_v3.R",
    " --mode cohort|nplus1",
    " --junctions junctions.tsv",
    " --splicesites splicesites.tsv",
    " --subread subread_count.txt",
    " --workdir TMP_DIR",
    " --out result.tsv",
    " [--sample_map sample_map.tsv]",
    " [--case_sampleID BAB15684-RBR1-RU1]",
    " [--q jaccard=3]",
    " [--padj_cutoff 1]",
    " [--pvalue_cutoff 0.05]",
    " [--expand_symbol TRUE|FALSE]",
    " [--annotate TRUE|FALSE]\n"
  ), call. = FALSE)
}

case_sampleID <- opt$case_sampleID %||% NULL

q_vec <- parse_named_numeric(opt$q %||% "jaccard=3")
padj_cutoff <- as_num(opt$padj_cutoff, 1)
pvalue_cutoff <- if (!is.null(opt$pvalue_cutoff) && !isTRUE(opt$pvalue_cutoff) && nzchar(opt$pvalue_cutoff)) {
  as_num(opt$pvalue_cutoff, NA_real_)
} else {
  NA_real_
}
expand_symbol <- as_bool(opt$expand_symbol, TRUE)
do_annotate <- as_bool(opt$annotate, TRUE)

## ------------------------ read inputs ------------------------
junctionCts <- fread(junction_path)
spliceSiteMeta <- fread(splicesite_path)

subread <- fread(subread_path, skip = 1)
# featureCounts columns usually: Geneid Chr Start End Strand Length <bam1> <bam2> ...
# we'll keep Geneid and sample columns
fixed_cols <- intersect(names(subread), c("Geneid","Chr","Start","End","Strand","Length"))
count_cols <- setdiff(names(subread), fixed_cols)

## ------------------------ map sample names to p_<safe> ------------------------
expected_pids <- NULL
safe2orig <- NULL
bamBase2p <- NULL

if (!is.null(sample_map_path)) {
  sm <- fread(sample_map_path)
  # required: sampleID, sampleID_safe, pID, bam_filepath
  if (!all(c("sampleID","sampleID_safe","pID","bam_filepath") %in% names(sm))) {
    stop("[FATAL] sample_map.tsv must contain columns: sampleID, sampleID_safe, pID, bam_filepath")
  }
  expected_pids <- sm$pID
  safe2orig <- setNames(sm$sampleID, sm$sampleID_safe)
  bamBase2p <- setNames(sm$pID, basename(sm$bam_filepath))
}

rename_vec <- setNames(count_cols, count_cols)

for (cc in count_cols) {
  b <- basename(cc)
  if (!is.null(bamBase2p) && b %in% names(bamBase2p)) {
    rename_vec[[cc]] <- bamBase2p[[b]]
  } else {
    # fallback: keep as-is (but this will likely break if not matching junction/splicesites)
    rename_vec[[cc]] <- cc
  }
}
setnames(subread, names(rename_vec), rename_vec)

# Convert Geneid -> spliceSiteID for merge
if (!"Geneid" %in% names(subread)) stop("[FATAL] subread_count.txt missing Geneid column")
subread[, Geneid := as.integer(Geneid)]
setnames(subread, "Geneid", "spliceSiteID")

# Keep only expected sample columns if sample_map exists
if (!is.null(expected_pids)) {
  missing_in_subread <- setdiff(expected_pids, names(subread))
  if (length(missing_in_subread) > 0) {
    # create missing columns as 0
    for (m in missing_in_subread) subread[[m]] <- 0L
  }
  keep_cols <- c("spliceSiteID", expected_pids)
  sub_counts <- subread[, ..keep_cols]
} else {
  # if no sample_map, assume subread already has p_* columns
  sub_counts <- subread[, c("spliceSiteID", grep("^p_", names(subread), value = TRUE)), with = FALSE]
  expected_pids <- setdiff(names(sub_counts), "spliceSiteID")
}

## ------------------------ build spliceSiteCts (safe merge, not cbind) ------------------------
spliceSiteCts <- merge(
  spliceSiteMeta,
  sub_counts,
  by = "spliceSiteID",
  all.x = TRUE,
  sort = FALSE
)
# NA -> 0 for counts
for (p in expected_pids) {
  if (!p %in% names(spliceSiteCts)) spliceSiteCts[[p]] <- 0L
  set(spliceSiteCts, which(is.na(spliceSiteCts[[p]])), p, 0L)
}

## ------------------------ ensure junctionCts has same sample columns ------------------------
missing_in_junc <- setdiff(expected_pids, names(junctionCts))
if (length(missing_in_junc) > 0) {
  for (m in missing_in_junc) junctionCts[[m]] <- 0L
}
junctionCts <- junctionCts[, c("seqnames","start","end","width","strand","startID","endID", expected_pids), with = FALSE]

sampleTable <- data.frame(sampleID = expected_pids)

## ------------------------ run FRASER ------------------------
fds <- FraserDataSet(
  colData    = sampleTable,
  junctions  = junctionCts,
  spliceSites= spliceSiteCts,
  workingDir = work_dir
)

fds <- call_with_bp(calculatePSIValues, fds)
fds <- call_with_bp(filterExpressionAndVariability, fds, minDeltaPsi = 0.0, filter = FALSE)
fds <- fds[mcols(fds, type = "j")[, "passed"], ]
fds <- call_with_bp(FRASER, fds, q = q_vec)

if (do_annotate) {
  txdb  <- TxDb.Hsapiens.UCSC.hg38.knownGene
  orgDb <- org.Hs.eg.db
  fds <- annotateRangesWithTxDb(fds, txdb = txdb, orgDb = orgDb)
}

res <- results(fds, padjCutoff = padj_cutoff)
df <- as.data.table(res)

## ------------------------ output selection ------------------------
# results() sampleID corresponds to your colData sampleID (i.e., p_<safe>) :contentReference[oaicite:6]{index=6}
if (mode == "nplus1") {
  if (is.null(case_sampleID)) stop("[FATAL] mode=nplus1 requires --case_sampleID")
  if (is.null(sample_map_path)) stop("[FATAL] mode=nplus1 strongly requires --sample_map to map case_sampleID")

  sm <- fread(sample_map_path)
  case_safe <- sm[sampleID == case_sampleID, sampleID_safe]
  if (length(case_safe) != 1) stop("[FATAL] case_sampleID not uniquely found in sample_map: ", case_sampleID)
  case_pid <- paste0("p_", case_safe)
  df <- df[sampleID == case_pid]
}

if (!is.na(pvalue_cutoff)) {
  df <- df[pValue < pvalue_cutoff]
}

# restore sampleID to original (BAB15684-RBR1-RU1) if mapping exists
if (!is.null(safe2orig)) {
  df[, sampleID_safe := sub("^p_", "", sampleID)]
  df[, sampleID := fifelse(sampleID_safe %in% names(safe2orig),
                           safe2orig[sampleID_safe],
                           sampleID_safe)]
  df[, sampleID_safe := NULL]
} else {
  df[, sampleID := sub("^p_", "", sampleID)]
}

if (expand_symbol && "hgncSymbol" %in% names(df)) {
  col_to_expand <- "hgncSymbol"
  by_cols <- setdiff(names(df), col_to_expand)
  df <- df[, .(hgncSymbol = unlist(tstrsplit(as.character(hgncSymbol), split=";", fixed = TRUE))), by = by_cols]
}

fwrite(df, out_path, sep = "\t")
