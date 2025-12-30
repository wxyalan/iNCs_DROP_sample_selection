#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(OUTRIDER)     # >= 1.17.2
  library(data.table)
  library(BiocParallel)
})

## =========================
## 0) Small utils
## =========================
`%||%` <- function(a, b) if (!is.null(a)) a else b

parse_args <- function(args) {
  # supports: --key value  OR  --flag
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

as_int <- function(x, default) {
  if (is.null(x)) return(default)
  v <- suppressWarnings(as.integer(x))
  if (is.na(v)) default else v
}
as_num <- function(x, default) {
  if (is.null(x)) return(default)
  v <- suppressWarnings(as.numeric(x))
  if (is.na(v)) default else v
}
as_chr <- function(x, default) {
  if (is.null(x)) default else as.character(x)
}
as_bool <- function(x, default) {
  if (is.null(x)) return(default)
  if (is.logical(x)) return(x)
  s <- tolower(trimws(as.character(x)))
  if (s %in% c("true","t","1","yes","y")) return(TRUE)
  if (s %in% c("false","f","0","no","n","")) return(FALSE)
  default
}

## =========================
## 1) Parallel control (no Slurm)
## =========================
set_parallel <- function(threads) {
  if (is.na(threads) || threads < 1) threads <- 1L
  data.table::setDTthreads(threads)
  bp <- if (threads == 1) BiocParallel::SerialParam() else BiocParallel::MulticoreParam(workers = threads)
  BiocParallel::register(bp, default = TRUE)
  message("[INFO] threads = ", threads)
  invisible(TRUE)
}

## =========================
## 2) Read GTF gene meta (NO comment.char; auto-detect header lines)
## =========================
count_gtf_header_lines <- function(gtf_path, max_lines = 5000L) {
  # count leading lines that start with '#'
  # (robust across different GTF header lengths)
  x <- readLines(gtf_path, n = max_lines, warn = FALSE)
  if (length(x) == 0) return(0L)
  is_header <- grepl("^\\s*#", x) | !nzchar(trimws(x))
  # find first non-header
  idx <- which(!is_header)[1]
  if (is.na(idx)) return(0L)
  as.integer(idx - 1L)
}

read_gtf_gene_meta <- function(gtf_path) {
  stopifnot(file.exists(gtf_path))
  skip_n <- count_gtf_header_lines(gtf_path)

  gtf <- data.table::fread(
    gtf_path,
    sep = "\t",
    header = FALSE,
    skip = skip_n,
    quote = "",
    fill = TRUE
  )
  if (ncol(gtf) < 9) stop("[FATAL] GTF seems malformed (<9 columns): ", gtf_path)

  setnames(gtf, paste0("V", 1:ncol(gtf)))
  # keep only first 9 columns (GTF core)
  gtf <- gtf[, 1:9, with = FALSE]
  setnames(gtf, paste0("V", 1:9))

  gtf <- gtf[V3 == "gene"]

  attrs <- gtf$V9
  gene_id <- ifelse(grepl('gene_id "', attrs),
                    sub('.*gene_id "([^"]+)".*', "\\1", attrs),
                    NA_character_)
  hgnc_id <- ifelse(grepl('hgnc_id "', attrs),
                    sub('.*hgnc_id "([^"]+)".*', "\\1", attrs),
                    NA_character_)
  gene_name <- ifelse(grepl('gene_name "', attrs),
                      sub('.*gene_name "([^"]+)".*', "\\1", attrs),
                      NA_character_)
  hgnc_id <- gsub("^HGNC:", "", hgnc_id)

  data.table(gene_id = gene_id, hgnc_id = hgnc_id, hgncSymbol = gene_name)
}

## =========================
## 3) Read RNASeQC GCT (skip first 2 lines)
## =========================
read_rnaseqc_gct_vec <- function(gct_path) {
  stopifnot(file.exists(gct_path))
  dt <- data.table::fread(gct_path, sep = "\t", header = TRUE, skip = 2, quote = "", fill = TRUE)
  if (ncol(dt) < 3) stop("[FATAL] GCT has <3 columns: ", gct_path)
  if (!all(c("Name", "Description") %in% names(dt))) {
    stop("[FATAL] GCT missing Name/Description columns: ", gct_path)
  }
  v <- suppressWarnings(as.numeric(dt[[3]]))
  names(v) <- as.character(dt[["Name"]])
  v
}

pick_gct_path <- function(qc_dir, sample_id, kind = c("gene_reads", "gene_tpm")) {
  kind <- match.arg(kind)
  rnaseqc_dir <- file.path(qc_dir, sample_id, "rnaseqc")
  if (!dir.exists(rnaseqc_dir)) stop("[FATAL] rnaseqc folder not found: ", rnaseqc_dir)

  pref <- file.path(rnaseqc_dir, paste0(sample_id, ".", kind, ".gct"))
  if (file.exists(pref)) return(pref)

  pat <- paste0("\\.", kind, "\\.gct$")
  hits <- list.files(rnaseqc_dir, pattern = pat, full.names = TRUE)
  if (length(hits) == 1) return(hits[[1]])

  stop("[FATAL] Cannot uniquely locate ", kind, " gct for sample ", sample_id,
       ". Tried: ", pref, " ; and found ", length(hits), " matches in ", rnaseqc_dir)
}

build_matrices_from_samples <- function(sample_ids, qc_dir) {
  stopifnot(length(sample_ids) >= 1, dir.exists(qc_dir))

  reads_list <- vector("list", length(sample_ids)); names(reads_list) <- sample_ids
  tpm_list   <- vector("list", length(sample_ids)); names(tpm_list) <- sample_ids

  gene_names_ref <- NULL

  for (i in seq_along(sample_ids)) {
    sid <- sample_ids[[i]]

    reads_path <- pick_gct_path(qc_dir, sid, "gene_reads")
    tpm_path   <- pick_gct_path(qc_dir, sid, "gene_tpm")

    rv <- read_rnaseqc_gct_vec(reads_path)
    tv <- read_rnaseqc_gct_vec(tpm_path)

    if (is.null(gene_names_ref)) {
      gene_names_ref <- names(rv)
    } else {
      if (!identical(gene_names_ref, names(rv))) {
        stop("[FATAL] Gene list/order mismatch in reads GCT for sample: ", sid,
             "\nLikely different annotations/settings were used across samples.")
      }
    }
    if (!identical(names(rv), names(tv))) stop("[FATAL] Reads vs TPM gene list mismatch within sample: ", sid)

    reads_list[[i]] <- rv
    tpm_list[[i]] <- tv
  }

  reads_mat <- do.call(cbind, reads_list)
  tpm_mat   <- do.call(cbind, tpm_list)
  colnames(reads_mat) <- sample_ids
  colnames(tpm_mat)   <- sample_ids
  rownames(reads_mat) <- gene_names_ref
  rownames(tpm_mat)   <- gene_names_ref

  list(counts = reads_mat, tpm = tpm_mat)
}

## =========================
## 4) TPM median of others
## =========================
leave_one_out_median_vec <- function(x) {
  n <- length(x)
  if (n <= 1) return(rep(NA_real_, n))

  o <- order(x)
  v <- x[o]
  r <- integer(n); r[o] <- seq_len(n)

  len <- n - 1
  if (len %% 2 == 1) {
    k <- (len + 1) / 2
    idx <- ifelse(r <= k, k + 1, k)
    return(v[idx])
  } else {
    k1 <- len / 2
    k2 <- k1 + 1
    idx1 <- ifelse(k1 < r, k1, k1 + 1)
    idx2 <- ifelse(k2 < r, k2, k2 + 1)
    return((v[idx1] + v[idx2]) / 2)
  }
}

compute_tpm_median_others <- function(tpm_mat, mode = c("leave_one_out", "overall")) {
  mode <- match.arg(mode)
  if (mode == "overall") {
    gene_med <- apply(tpm_mat, 1, median, na.rm = TRUE)
    med_mat <- matrix(gene_med, nrow = nrow(tpm_mat), ncol = ncol(tpm_mat),
                      dimnames = dimnames(tpm_mat))
    return(med_mat)
  }

  med_mat <- matrix(NA_real_, nrow = nrow(tpm_mat), ncol = ncol(tpm_mat),
                    dimnames = dimnames(tpm_mat))
  for (i in seq_len(nrow(tpm_mat))) {
    med_mat[i, ] <- leave_one_out_median_vec(tpm_mat[i, ])
    if (i %% 5000 == 0) message("[INFO] TPM leave-one-out median processed genes: ", i, "/", nrow(tpm_mat))
  }
  med_mat
}

## =========================
## =========================
## =========================
## 5) OUTRIDER run (Strict Masking via Setter)
## =========================
run_outrider <- function(count_mat, sample_ids, iterations, alternative, padj_method, padj_cutoff, 
                         use_oht, manual_q, mask_samples) {
  
  sample_list <- data.frame(sampleID = sample_ids, stringsAsFactors = FALSE)
  rownames(sample_list) <- sample_ids

  ods <- OutriderDataSet(countData = count_mat, colData = sample_list)
  ods <- estimateSizeFactors(ods)

  # --- Handle sample masking (The Robust Way) ---
  # 1. 获取当前所有样品的 Mask 向量 (默认为全 FALSE)
  #    使用官方 accessor 确保兼容性
  current_mask <- sampleExclusionMask(ods) 
  
  # 如果第一次获取是 NULL (老版本可能发生)，手动初始化全 FALSE
  if (is.null(current_mask)) {
      current_mask <- rep(FALSE, ncol(ods))
  }

  if (!is.null(mask_samples) && length(mask_samples) > 0) {
      message("\n[DEBUG] Processing Mask Request for: ", paste(mask_samples, collapse=", "))
      
      # 2. 找到需要 Mask 的样品的“位置索引”
      #    match 返回的是数字索引 (例如: 1, 5, 20...)
      mask_indices <- match(mask_samples, colnames(ods))
      
      # 去除匹配不到的 (NA)
      found_indices <- mask_indices[!is.na(mask_indices)]
      
      if (length(found_indices) > 0) {
          # 3. 修改向量中的对应位置为 TRUE
          current_mask[found_indices] <- TRUE
          
          # 4. 【关键步骤】使用官方函数将修改后的完整向量写回对象
          #    这会触发 OUTRIDER 内部的更新机制
          sampleExclusionMask(ods) <- current_mask
          
          message("[DEBUG] Successfully updated mask using official setter.")
          message(paste("       - Masked Index:", paste(found_indices, collapse=", ")))
      } else {
          warning("[WARN] None of the requested mask samples were found in the dataset!")
      }
  }

  # --- Final Verification ---
  # 再次读取，确认修改生效
  final_mask_count <- sum(sampleExclusionMask(ods))
  message("\n[CHECK] Final Verification: Total samples actually masked in object = ", final_mask_count)
  
  if (final_mask_count == 0 && !is.null(mask_samples)) {
     stop("[FATAL] Masking failed! The object refused to update the mask. Check sample IDs.")
  }

  # --- Fitting ---
  if (use_oht) {
    message("[INFO] Auto-encoding dimension: Using Optimal Hard Thresholding (OHT)...")
    ods <- estimateBestQ(ods)
    ods <- controlForConfounders(ods, iterations = iterations)
  } else {
    message("[INFO] Auto-encoding dimension: Manual q = ", manual_q)
    # 显式传递 q 进行 fit
    ods <- controlForConfounders(ods, q = manual_q, iterations = iterations)
  }

  # fit 步骤通常包含在 controlForConfounders 里，但显式调用确保参数更新
  ods <- fit(ods)
  
  ods <- computePvalues(ods, alternative = alternative, method = padj_method)
  ods <- computeZscores(ods)
  res <- results(ods, padjCutoff = padj_cutoff)
  as.data.table(res)
}

## =========================
## 6) Main
## =========================
opt <- parse_args(commandArgs(trailingOnly = TRUE))

mode <- as_chr(opt$mode, NA_character_)
if (is.na(mode) || !mode %in% c("cohort", "case_ref")) {
  stop(paste(
    "Usage examples:\n",
    "  Rscript outrider_combined.R --mode cohort --sample_info sample_info.tsv --qc_dir /path/qc_data \\\n",
    "    --gtf gencode.gtf --out cohort.outrider.tsv --threads 8 --min_row_sum 50 --iterations 10 \\\n",
    "    --alternative two.sided --padj_method BY --padj_cutoff 1 --tpm_median_mode leave_one_out \\\n",
    "    --use_oht TRUE --mask_samples SampleA,SampleB\n\n",
    "  Rscript outrider_combined.R --mode case_ref --sample_info sample_info.tsv --qc_dir /path/qc_data \\\n",
    "    --gtf gencode.gtf --out CASE.outrider.tsv --case_id BAB15684-RBR1-RU1 \\\n",
    "    --threads 8 --min_row_sum 1 --iterations 10 --tpm_median_mode leave_one_out \\\n",
    "    --use_oht FALSE --q 15 --mask_samples BAB15684-RBR1-RU1\n",
    sep = ""
  ), call. = FALSE)
}

threads <- as_int(opt$threads, 4L)
set_parallel(threads)

sample_info_path <- as_chr(opt$sample_info, NA_character_)
qc_dir <- as_chr(opt$qc_dir, NA_character_)
gtf_path <- as_chr(opt$gtf, NA_character_)
out_path <- as_chr(opt$out, NA_character_)

iterations  <- as_int(opt$iterations, 10L)
alternative <- as_chr(opt$alternative, "two.sided")
padj_method <- as_chr(opt$padj_method, "BY")
padj_cutoff <- as_num(opt$padj_cutoff, 1)

min_row_sum <- as_num(opt$min_row_sum, 1)
tpm_median_mode <- as_chr(opt$tpm_median_mode, "leave_one_out")

# --- Q Arguments ---
use_oht <- as_bool(opt$use_oht, TRUE)
manual_q <- as_int(opt$q, NULL)

# --- New Mask Arguments ---
mask_input <- as_chr(opt$mask_samples, NULL)
mask_samples <- NULL
if (!is.null(mask_input)) {
    # split by comma, remove whitespace
    mask_samples <- trimws(unlist(strsplit(mask_input, ",")))
    mask_samples <- mask_samples[nzchar(mask_samples)]
}

# Validation logic for Q
if (!use_oht) {
  if (is.null(manual_q)) {
    stop("[FATAL] You set --use_oht FALSE but did not provide --q <integer>.")
  }
  if (manual_q < 1) {
    stop("[FATAL] Manual q must be >= 1.")
  }
}

if (!tpm_median_mode %in% c("leave_one_out", "overall")) {
  stop("[FATAL] --tpm_median_mode must be leave_one_out or overall")
}

if (is.na(sample_info_path) || is.na(qc_dir) || is.na(gtf_path) || is.na(out_path)) {
  stop("[FATAL] Missing required args: --sample_info, --qc_dir, --gtf, --out")
}
stopifnot(file.exists(sample_info_path), dir.exists(qc_dir), file.exists(gtf_path))

gencode_dt <- read_gtf_gene_meta(gtf_path)

if (mode == "cohort") {
  info <- fread(sample_info_path)
  if (!("sampleID" %in% names(info))) stop("[FATAL] sample_info.tsv must contain column: sampleID")
  if (!("Do_DROP" %in% names(info))) stop("[FATAL] sample_info.tsv must contain column: Do_DROP (TRUE/FALSE)")

  do_drop <- vapply(info[["Do_DROP"]], function(x) as_bool(x, default = FALSE), logical(1))
  sel <- unique(as.character(info$sampleID[do_drop]))
  if (length(sel) < 2) stop("[FATAL] cohort mode needs >=2 samples with Do_DROP==TRUE")

  message("[INFO] cohort samples selected (Do_DROP==TRUE): ", length(sel))

  mats <- build_matrices_from_samples(sel, qc_dir)
  count_mat <- mats$counts
  tpm_mat   <- mats$tpm

  keep <- rowSums(count_mat) >= min_row_sum
  count_mat <- count_mat[keep, , drop = FALSE]
  tpm_mat   <- tpm_mat[keep, , drop = FALSE]
  message("[INFO] genes kept after min_row_sum=", min_row_sum, ": ", nrow(count_mat))
    
  if (!use_oht && manual_q >= ncol(count_mat)) {
      stop(sprintf("[FATAL] Manual q (%d) must be strictly smaller than the number of samples (%d).", manual_q, ncol(count_mat)))
  }

  res_dt <- run_outrider(count_mat, colnames(count_mat), iterations, alternative, padj_method, padj_cutoff, use_oht, manual_q, mask_samples)
  res_dt[, fc := 2^(l2fc)]

  res_dt <- merge(res_dt, gencode_dt, by.x = "geneID", by.y = "gene_id", all.x = TRUE)

  gi <- match(res_dt$geneID, rownames(tpm_mat))
  si <- match(res_dt$sampleID, colnames(tpm_mat))
  res_dt[, TPM := tpm_mat[cbind(gi, si)]]

  med_others_mat <- compute_tpm_median_others(tpm_mat, mode = tpm_median_mode)
  res_dt[, TPM_median_others := med_others_mat[cbind(gi, si)]]

  fwrite(res_dt, out_path, sep = "\t", quote = FALSE, na = "NA")
  message("[DONE] cohort OUTRIDER written: ", out_path)

} else if (mode == "case_ref") {
  case_id <- as_chr(opt$case_id, NA_character_)
  if (is.na(case_id)) stop("[FATAL] case_ref mode requires --case_id (sampleID)")

  info <- fread(sample_info_path)
  if (!("sampleID" %in% names(info))) stop("[FATAL] sample_info.tsv must contain column: sampleID")
  if (!("Do_DROP" %in% names(info))) stop("[FATAL] sample_info.tsv must contain column: Do_DROP (TRUE/FALSE)")

  do_drop <- vapply(info[["Do_DROP"]], function(x) as_bool(x, default = FALSE), logical(1))
  ref <- unique(as.character(info$sampleID[do_drop]))
  ref <- setdiff(ref, case_id)

  if (length(ref) < 2) stop("[FATAL] Need >=2 reference samples with Do_DROP==TRUE (excluding case)")

  all_samples <- c(ref, case_id)
  message("[INFO] reference N=", length(ref), "; case=", case_id)

  mats <- build_matrices_from_samples(all_samples, qc_dir)
  count_mat <- mats$counts
  tpm_mat   <- tpm_mat[keep, , drop = FALSE]

  keep <- rowSums(count_mat) >= min_row_sum
  count_mat <- count_mat[keep, , drop = FALSE]
  tpm_mat   <- tpm_mat[keep, , drop = FALSE]
  message("[INFO] genes kept after min_row_sum=", min_row_sum, ": ", nrow(count_mat))

  if (!use_oht && manual_q >= ncol(count_mat)) {
      stop(sprintf("[FATAL] Manual q (%d) must be strictly smaller than the number of samples (%d).", manual_q, ncol(count_mat)))
  }

  res_dt <- run_outrider(count_mat, colnames(count_mat), iterations, alternative, padj_method, padj_cutoff, use_oht, manual_q, mask_samples)
  res_dt[, fc := 2^(l2fc)]

  res_dt <- merge(res_dt, gencode_dt, by.x = "geneID", by.y = "gene_id", all.x = TRUE)

  gi <- match(res_dt$geneID, rownames(tpm_mat))
  si <- match(res_dt$sampleID, colnames(tpm_mat))
  res_dt[, TPM := tpm_mat[cbind(gi, si)]]

  med_others_mat <- compute_tpm_median_others(tpm_mat, mode = tpm_median_mode)
  res_dt[, TPM_median_others := med_others_mat[cbind(gi, si)]]

  res_case <- res_dt[sampleID == case_id]
  fwrite(res_case, out_path, sep = "\t", quote = FALSE, na = "NA")
  message("[DONE] case_ref OUTRIDER written: ", out_path)
}

message("\n---- sessionInfo ----")
print(sessionInfo())