#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  benchmark_dada2_pipeline.sh \
    --input-dir /path/to/fastq_dir \
    --output-dir /path/to/output_dir \
    --params-tsv /path/to/params.tsv \
    --primer-strategy cutadapt|trimleft \
    --forward-primer GTGYCAGCMGCCGCGGTAA \
    --reverse-primer CCGYCAATTYMTTTRAGTTT

Required columns in params.tsv:
  forward_trim  reverse_trim  forward_max_ee  reverse_max_ee

Notes:
  - The script expects paired-end files named like *_R1.fastq.gz and *_R2.fastq.gz.
  - primer-strategy=cutadapt removes primers first with cutadapt, then runs dada2 filterAndTrim.
  - primer-strategy=trimleft uses fixed trimLeft values equal to primer lengths and does not run cutadapt.
  - The final table dada2_results.tsv is designed to be ingested by:
      python -m almaviva.cli benchmark --dada2-results /path/to/dada2_results.tsv
EOF
}

INPUT_DIR=""
OUTPUT_DIR=""
PARAMS_TSV=""
PRIMER_STRATEGY=""
FORWARD_PRIMER=""
REVERSE_PRIMER=""
THREADS="${THREADS:-4}"
DADA2_RSCRIPT="${DADA2_RSCRIPT:-Rscript}"
DADA2_MULTITHREAD="${DADA2_MULTITHREAD:-FALSE}"
DADA2_NBASES="${DADA2_NBASES:-0}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --input-dir)
      INPUT_DIR="$2"
      shift 2
      ;;
    --output-dir)
      OUTPUT_DIR="$2"
      shift 2
      ;;
    --params-tsv)
      PARAMS_TSV="$2"
      shift 2
      ;;
    --primer-strategy)
      PRIMER_STRATEGY="$2"
      shift 2
      ;;
    --forward-primer)
      FORWARD_PRIMER="$2"
      shift 2
      ;;
    --reverse-primer)
      REVERSE_PRIMER="$2"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

if [[ -z "$INPUT_DIR" || -z "$OUTPUT_DIR" || -z "$PARAMS_TSV" || -z "$PRIMER_STRATEGY" || -z "$FORWARD_PRIMER" || -z "$REVERSE_PRIMER" ]]; then
  usage >&2
  exit 2
fi

if [[ ! -d "$INPUT_DIR" ]]; then
  echo "Input directory not found: $INPUT_DIR" >&2
  exit 2
fi

if [[ ! -f "$PARAMS_TSV" ]]; then
  echo "Parameter TSV not found: $PARAMS_TSV" >&2
  exit 2
fi

if [[ "$PRIMER_STRATEGY" != "cutadapt" && "$PRIMER_STRATEGY" != "trimleft" ]]; then
  echo "Unsupported primer strategy: $PRIMER_STRATEGY" >&2
  exit 2
fi

command -v "$DADA2_RSCRIPT" >/dev/null 2>&1 || { echo "Rscript is required: $DADA2_RSCRIPT" >&2; exit 2; }
if [[ "$PRIMER_STRATEGY" == "cutadapt" ]]; then
  command -v cutadapt >/dev/null 2>&1 || { echo "cutadapt is required for primer-strategy=cutadapt." >&2; exit 2; }
fi

mkdir -p "$OUTPUT_DIR"

FORWARD_TRIMLEFT=${#FORWARD_PRIMER}
REVERSE_TRIMLEFT=${#REVERSE_PRIMER}
PREPARED_DIR="$OUTPUT_DIR/prepared_reads"
mkdir -p "$PREPARED_DIR"

shopt -s nullglob
forward_files=("$INPUT_DIR"/*_R1*.fastq.gz "$INPUT_DIR"/*_R1*.fastq "$INPUT_DIR"/*_r1*.fastq.gz "$INPUT_DIR"/*_r1*.fastq)
shopt -u nullglob

if [[ ${#forward_files[@]} -eq 0 ]]; then
  echo "No forward FASTQ files matching *_R1* were found in $INPUT_DIR" >&2
  exit 2
fi

prepare_reads() {
  local fwd="$1"
  local rev="$2"
  local sample="$3"
  local out_fwd="$PREPARED_DIR/${sample}_R1.fastq.gz"
  local out_rev="$PREPARED_DIR/${sample}_R2.fastq.gz"

  if [[ "$PRIMER_STRATEGY" == "cutadapt" ]]; then
    cutadapt \
      -j "$THREADS" \
      --pair-filter=both \
      --discard-untrimmed \
      -g "$FORWARD_PRIMER" \
      -G "$REVERSE_PRIMER" \
      -o "$out_fwd" \
      -p "$out_rev" \
      "$fwd" "$rev"
  else
    ln -sf "$fwd" "$out_fwd"
    ln -sf "$rev" "$out_rev"
  fi
}

for fwd in "${forward_files[@]}"; do
  base=$(basename "$fwd")
  sample="${base%%_R1*}"
  if [[ "$sample" == "$base" ]]; then
    sample="${base%%_r1*}"
  fi
  rev_candidate_gz="$INPUT_DIR/${sample}_R2.fastq.gz"
  rev_candidate_plain="$INPUT_DIR/${sample}_R2.fastq"
  rev_candidate_gz_illumina="$INPUT_DIR/${sample}_R2_001.fastq.gz"
  rev_candidate_plain_illumina="$INPUT_DIR/${sample}_R2_001.fastq"
  rev_candidate_gz_lower="$INPUT_DIR/${sample}_r2.fastq.gz"
  rev_candidate_plain_lower="$INPUT_DIR/${sample}_r2.fastq"
  if [[ -f "$rev_candidate_gz" ]]; then
    rev="$rev_candidate_gz"
  elif [[ -f "$rev_candidate_plain" ]]; then
    rev="$rev_candidate_plain"
  elif [[ -f "$rev_candidate_gz_illumina" ]]; then
    rev="$rev_candidate_gz_illumina"
  elif [[ -f "$rev_candidate_plain_illumina" ]]; then
    rev="$rev_candidate_plain_illumina"
  elif [[ -f "$rev_candidate_gz_lower" ]]; then
    rev="$rev_candidate_gz_lower"
  elif [[ -f "$rev_candidate_plain_lower" ]]; then
    rev="$rev_candidate_plain_lower"
  else
    echo "Reverse FASTQ not found for sample: $sample" >&2
    exit 2
  fi
  prepare_reads "$fwd" "$rev" "$sample"
done

RESULTS_TSV="$OUTPUT_DIR/dada2_results.tsv"
ASVS_TSV="$OUTPUT_DIR/dada2_asvs.tsv"
printf 'forward_trim\treverse_trim\tforward_max_ee\treverse_max_ee\tprimer_strategy\tinput_reads\tfiltered_reads\tdenoisedF\tdenoisedR\tmerged\tnonchim_reads\tasvs\n' > "$RESULTS_TSV"
printf 'forward_trim\treverse_trim\tforward_max_ee\treverse_max_ee\tprimer_strategy\tsequence\tabundance\n' > "$ASVS_TSV"

tail -n +2 "$PARAMS_TSV" | while IFS=$'\t' read -r forward_trim reverse_trim forward_max_ee reverse_max_ee; do
  [[ -z "$forward_trim" ]] && continue
  run_id="f${forward_trim}_r${reverse_trim}_ee${forward_max_ee}_${reverse_max_ee}"
  run_dir="$OUTPUT_DIR/$run_id"
  filt_dir="$run_dir/filtered"
  mkdir -p "$filt_dir"

  export BENCHMARK_PREPARED_DIR="$PREPARED_DIR"
  export BENCHMARK_FILTERED_DIR="$filt_dir"
  export BENCHMARK_RESULTS_TSV="$RESULTS_TSV"
  export BENCHMARK_ASVS_TSV="$ASVS_TSV"
  export BENCHMARK_FORWARD_TRIM="$forward_trim"
  export BENCHMARK_REVERSE_TRIM="$reverse_trim"
  export BENCHMARK_FORWARD_MAX_EE="$forward_max_ee"
  export BENCHMARK_REVERSE_MAX_EE="$reverse_max_ee"
  export BENCHMARK_PRIMER_STRATEGY="$PRIMER_STRATEGY"
  export BENCHMARK_FORWARD_TRIMLEFT="$FORWARD_TRIMLEFT"
  export BENCHMARK_REVERSE_TRIMLEFT="$REVERSE_TRIMLEFT"
  export BENCHMARK_RUN_ID="$run_id"
  export BENCHMARK_DADA2_MULTITHREAD="$DADA2_MULTITHREAD"
  export BENCHMARK_DADA2_NBASES="$DADA2_NBASES"

  echo "Running DADA2 benchmark for $run_id" >&2

  "$DADA2_RSCRIPT" - <<'EOF'
suppressPackageStartupMessages(library(dada2))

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
  tryCatch(
    sum(getUniques(x)),
    error = function(e) {
      0
    }
  )
}

prepared_dir <- Sys.getenv("BENCHMARK_PREPARED_DIR")
filtered_dir <- Sys.getenv("BENCHMARK_FILTERED_DIR")
results_tsv <- Sys.getenv("BENCHMARK_RESULTS_TSV")
asvs_tsv <- Sys.getenv("BENCHMARK_ASVS_TSV")
forward_trim <- as.integer(Sys.getenv("BENCHMARK_FORWARD_TRIM"))
reverse_trim <- as.integer(Sys.getenv("BENCHMARK_REVERSE_TRIM"))
forward_max_ee <- as.numeric(Sys.getenv("BENCHMARK_FORWARD_MAX_EE"))
reverse_max_ee <- as.numeric(Sys.getenv("BENCHMARK_REVERSE_MAX_EE"))
primer_strategy <- Sys.getenv("BENCHMARK_PRIMER_STRATEGY")
forward_trimleft <- as.integer(Sys.getenv("BENCHMARK_FORWARD_TRIMLEFT"))
reverse_trimleft <- as.integer(Sys.getenv("BENCHMARK_REVERSE_TRIMLEFT"))
run_id <- Sys.getenv("BENCHMARK_RUN_ID")
multithread_value <- tolower(Sys.getenv("BENCHMARK_DADA2_MULTITHREAD"))
multithread <- multithread_value %in% c("1", "true", "yes")
nbases <- as.numeric(Sys.getenv("BENCHMARK_DADA2_NBASES"))
if (is.na(nbases) || nbases <= 0) {
  nbases <- NULL
}

cat(sprintf("DADA2 start %s\n", run_id), file = stderr())

fwd <- sort(list.files(prepared_dir, pattern = "_R1\\.fastq(\\.gz)?$", full.names = TRUE))
rev <- sort(list.files(prepared_dir, pattern = "_R2\\.fastq(\\.gz)?$", full.names = TRUE))
if (length(fwd) != length(rev) || length(fwd) == 0) {
  stop("Prepared reads are missing or unbalanced.")
}

filt_fwd <- file.path(filtered_dir, basename(fwd))
filt_rev <- file.path(filtered_dir, basename(rev))

trim_left <- c(0L, 0L)
if (primer_strategy == "trimleft") {
  trim_left <- c(forward_trimleft, reverse_trimleft)
}

filter_stats <- suppressWarnings(
  filterAndTrim(
    fwd,
    filt_fwd,
    rev,
    filt_rev,
    truncLen = c(forward_trim, reverse_trim),
    trimLeft = trim_left,
    maxEE = c(forward_max_ee, reverse_max_ee),
    truncQ = 2,
    rm.phix = TRUE,
    compress = TRUE,
    multithread = FALSE
  )
)

if (is.null(nbases)) {
  err_f <- learnErrors(filt_fwd, multithread = multithread, verbose = FALSE)
} else {
  err_f <- learnErrors(filt_fwd, multithread = multithread, verbose = FALSE, nbases = nbases)
}
cat(sprintf("DADA2 %s: learnErrors forward done\n", run_id), file = stderr())
if (is.null(nbases)) {
  err_r <- learnErrors(filt_rev, multithread = multithread, verbose = FALSE)
} else {
  err_r <- learnErrors(filt_rev, multithread = multithread, verbose = FALSE, nbases = nbases)
}
cat(sprintf("DADA2 %s: learnErrors reverse done\n", run_id), file = stderr())
dada_f <- dada(filt_fwd, err = err_f, multithread = multithread, verbose = FALSE)
cat(sprintf("DADA2 %s: dada forward done\n", run_id), file = stderr())
dada_r <- dada(filt_rev, err = err_r, multithread = multithread, verbose = FALSE)
cat(sprintf("DADA2 %s: dada reverse done\n", run_id), file = stderr())
mergers <- mergePairs(dada_f, filt_fwd, dada_r, filt_rev, verbose = FALSE)
cat(sprintf("DADA2 %s: merge done\n", run_id), file = stderr())

merged <- 0L
seqtab_nochim <- matrix(numeric(0), nrow = 0, ncol = 0)
if (length(mergers) > 0) {
  merged <- sum(sapply(mergers, get_read_count))
  seqtab <- makeSequenceTable(mergers)
  if (!is.null(dim(seqtab)) && ncol(seqtab) > 0) {
    seqtab_nochim <- removeBimeraDenovo(seqtab, method = "consensus", multithread = multithread, verbose = FALSE)
    cat(sprintf("DADA2 %s: chimera removal done\n", run_id), file = stderr())
  } else {
    cat(sprintf("DADA2 %s: no merged sequence table produced\n", run_id), file = stderr())
  }
} else {
  cat(sprintf("DADA2 %s: mergePairs returned no mergers\n", run_id), file = stderr())
}

input_reads <- sum(filter_stats[, "reads.in"])
filtered_reads <- sum(filter_stats[, "reads.out"])
denoised_f <- sum(sapply(dada_f, get_read_count))
denoised_r <- sum(sapply(dada_r, get_read_count))
nonchim_reads <- sum(seqtab_nochim)
asvs <- ncol(seqtab_nochim)

line <- paste(
  forward_trim,
  reverse_trim,
  forward_max_ee,
  reverse_max_ee,
  primer_strategy,
  input_reads,
  filtered_reads,
  denoised_f,
  denoised_r,
  merged,
  nonchim_reads,
  asvs,
  sep = "\t"
)
cat(line, file = results_tsv, sep = "\n", append = TRUE)

if (ncol(seqtab_nochim) > 0) {
  asv_abundance <- colSums(seqtab_nochim)
  asv_sequences <- colnames(seqtab_nochim)
  asv_lines <- paste(
    forward_trim,
    reverse_trim,
    forward_max_ee,
    reverse_max_ee,
    primer_strategy,
    asv_sequences,
    as.integer(asv_abundance),
    sep = "\t"
  )
  cat(paste(asv_lines, collapse = "\n"), file = asvs_tsv, sep = "\n", append = TRUE)
  cat("\n", file = asvs_tsv, append = TRUE)
}
EOF
done

echo "DADA2 benchmark results written to: $RESULTS_TSV"
echo "DADA2 ASV table written to: $ASVS_TSV"
