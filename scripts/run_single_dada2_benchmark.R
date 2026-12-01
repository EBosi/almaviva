#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(dada2))

args <- commandArgs(trailingOnly = TRUE)

parse_args <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) {
      stop(sprintf("Unexpected argument: %s", key))
    }
    if (i == length(args)) {
      stop(sprintf("Missing value for %s", key))
    }
    out[[substring(key, 3)]] <- args[[i + 1]]
    i <- i + 2
  }
  out
}

required <- c(
  "input-dir",
  "output-dir",
  "forward-trim",
  "reverse-trim",
  "forward-max-ee",
  "reverse-max-ee"
)

opts <- parse_args(args)
missing <- setdiff(required, names(opts))
if (length(missing) > 0) {
  stop(sprintf("Missing required arguments: %s", paste(missing, collapse = ", ")))
}

input_dir <- normalizePath(opts[["input-dir"]], mustWork = TRUE)
output_dir <- opts[["output-dir"]]
forward_trim <- as.integer(opts[["forward-trim"]])
reverse_trim <- as.integer(opts[["reverse-trim"]])
forward_max_ee <- as.numeric(opts[["forward-max-ee"]])
reverse_max_ee <- as.numeric(opts[["reverse-max-ee"]])
forward_trimleft <- as.integer(if (!is.null(opts[["forward-trimleft"]])) opts[["forward-trimleft"]] else 0)
reverse_trimleft <- as.integer(if (!is.null(opts[["reverse-trimleft"]])) opts[["reverse-trimleft"]] else 0)
nbases <- if (!is.null(opts[["nbases"]])) as.numeric(opts[["nbases"]]) else NA_real_
multithread <- FALSE
if (!is.null(opts[["multithread"]])) {
  multithread <- tolower(opts[["multithread"]]) %in% c("1", "true", "yes")
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
log_path <- file.path(output_dir, "run.log")
result_path <- file.path(output_dir, "result.tsv")
asv_path <- file.path(output_dir, "asvs.tsv")

log_line <- function(...) {
  text <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " ", paste(..., collapse = ""))
  cat(text, "\n", file = log_path, append = TRUE)
  flush.console()
}

get_read_count <- function(x) {
  if (is.null(x) || length(x) == 0) {
    return(0)
  }
  if (is.data.frame(x)) {
    if ("abundance" %in% names(x)) {
      return(sum(x$abundance))
    }
    return(nrow(x))
  }
  if (is.matrix(x)) {
    return(sum(x))
  }
  tryCatch(sum(getUniques(x)), error = function(e) 0)
}

write_result <- function(row) {
  write.table(
    row,
    file = result_path,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )
}

write_asvs <- function(seqtab_nochim) {
  if (is.null(seqtab_nochim) || ncol(seqtab_nochim) == 0) {
    write.table(
      data.frame(sequence = character(), abundance = numeric()),
      file = asv_path,
      sep = "\t",
      row.names = FALSE,
      quote = FALSE
    )
    return()
  }
  abundances <- colSums(seqtab_nochim)
  rows <- data.frame(
    sequence = names(abundances),
    abundance = as.numeric(abundances)
  )
  write.table(rows, file = asv_path, sep = "\t", row.names = FALSE, quote = FALSE)
}

log_line("Benchmark start")

fwd <- sort(list.files(input_dir, pattern = "_R1(_001)?\\.fastq(\\.gz)?$", full.names = TRUE))
rev <- sort(list.files(input_dir, pattern = "_R2(_001)?\\.fastq(\\.gz)?$", full.names = TRUE))
if (length(fwd) == 0 || length(fwd) != length(rev)) {
  stop("Input directory does not contain balanced R1/R2 FASTQs.")
}

filt_dir <- file.path(output_dir, "filtered")
dir.create(filt_dir, recursive = TRUE, showWarnings = FALSE)
filt_fwd <- file.path(filt_dir, basename(fwd))
filt_rev <- file.path(filt_dir, basename(rev))

filter_stats <- suppressWarnings(
  filterAndTrim(
    fwd,
    filt_fwd,
    rev,
    filt_rev,
    truncLen = c(forward_trim, reverse_trim),
    trimLeft = c(forward_trimleft, reverse_trimleft),
    maxEE = c(forward_max_ee, reverse_max_ee),
    truncQ = 2,
    rm.phix = TRUE,
    compress = TRUE,
    multithread = FALSE
  )
)
log_line("filterAndTrim done")

if (is.na(nbases) || nbases <= 0) {
  err_f <- learnErrors(filt_fwd, multithread = multithread, verbose = TRUE)
} else {
  err_f <- learnErrors(filt_fwd, multithread = multithread, verbose = TRUE, nbases = nbases)
}
log_line("learnErrors forward done")

if (is.na(nbases) || nbases <= 0) {
  err_r <- learnErrors(filt_rev, multithread = multithread, verbose = TRUE)
} else {
  err_r <- learnErrors(filt_rev, multithread = multithread, verbose = TRUE, nbases = nbases)
}
log_line("learnErrors reverse done")

dada_f <- dada(filt_fwd, err = err_f, multithread = multithread, verbose = FALSE)
log_line("dada forward done")
dada_r <- dada(filt_rev, err = err_r, multithread = multithread, verbose = FALSE)
log_line("dada reverse done")
mergers <- mergePairs(dada_f, filt_fwd, dada_r, filt_rev, verbose = FALSE)
log_line("mergePairs done")
seqtab <- makeSequenceTable(mergers)
seqtab_nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = multithread, verbose = FALSE)
log_line("removeBimeraDenovo done")

input_reads <- if (is.matrix(filter_stats) || is.data.frame(filter_stats)) sum(filter_stats[, 1]) else 0
filtered_reads <- if (is.matrix(filter_stats) || is.data.frame(filter_stats)) sum(filter_stats[, 2]) else 0
denoised_f <- get_read_count(dada_f)
denoised_r <- get_read_count(dada_r)
merged_reads <- get_read_count(mergers)
nonchim_reads <- if (nrow(seqtab_nochim) == 0 || ncol(seqtab_nochim) == 0) 0 else sum(seqtab_nochim)
asv_count <- if (is.null(seqtab_nochim)) 0 else ncol(seqtab_nochim)

write_result(
  data.frame(
    forward_trim = forward_trim,
    reverse_trim = reverse_trim,
    forward_max_ee = forward_max_ee,
    reverse_max_ee = reverse_max_ee,
    input_reads = input_reads,
    filtered_reads = filtered_reads,
    denoisedF = denoised_f,
    denoisedR = denoised_r,
    merged = merged_reads,
    nonchim_reads = nonchim_reads,
    asvs = asv_count
  )
)
write_asvs(seqtab_nochim)
log_line("Benchmark done")
