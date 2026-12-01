# Three-platform mock benchmark

The dataset-specific scripts operate in `../analyses/three_platform_mock` relative
to this repository. They preserve raw FASTQ files and reject existing run output
directories rather than replacing completed results.

## Execution

Prerequisites are the completed `preprocess_v1` run, provisional v3 reference
amplicons, and the upstream FIGARO checkout at commit
`0916f0d593eb6ee8e7fd210d7e48171882f7c219` in `figaro_upstream`.
The FIGARO interpreter is currently the local AmpWrap Python environment; it is
an execution dependency, not the source of the FIGARO algorithm.

From the repository parent directory:

```bash
python almaviva/scripts/run_three_platform_comparison.py
python almaviva/scripts/build_genome_mock_truth.py
PYTHONPATH=almaviva/src MPLCONFIGDIR=/tmp/almaviva_benchmark_mpl \
  python almaviva/scripts/summarize_three_platform_comparison.py
```

The first command completes normalization, recommendations and six sequential
DADA2 runs. The second requires the first to finish successfully. Output goes
to `comparison_v1`; summaries go to its `summary` subdirectory. A failure leaves
logs and partial output for diagnosis. There is no automatic resume or overwrite.
An initial failed CLI normalization attempt is separately archived as
`comparison_v1_failed_cli`; it produced no benchmark results.

The wrapper `figaro_two_cores.py` replaces only the runtime worker-count function.
Upstream code remains unchanged. Scientific parameters are recorded in the run
provenance, alongside source hashes and command exit status. The reference length
and local interpreter paths are deliberately explicit; this is a study runner,
not a general-purpose public CLI.

## Contracts

- Input normalization uses mock-only prefix modal lengths per platform/direction,
  crops longer reads, excludes pairs with a shorter mate, and validates IDs and
  sequence/quality lengths. It does not quality-filter. Both recommenders and
  DADA2 methods receive the same resulting sample inputs.
- Controls are excluded from parameter selection and error learning. Consensus
  chimera removal uses mock samples only; control chimera detection is separate.
- DADA2 has minOverlap=20, maxMismatch=0, truncQ=2, maxN=0, trimLeft=0,
  minLen=20, rm.phix=FALSE and rm.lowcomplex=0. PhiX/complexity removal is disabled
  to match the empirical retention contract. Selected truncLen and maxEE are
  the only filter differences between recommenders within a platform.
- DADA2 saves ASV counts by sample and counts at each analysis stage; controls
  remain separate throughout summary statistics. Zero-output samples are kept
  in tracking, rather than silently dropped from the benchmark.
- Truth metrics use the tested `almaviva.truth` implementation. Zymo v3 is
  explicitly provisional because the lot is unknown. The manufacturer's 16S
  abundance column is split across reference copies before identical amplicons
  are collapsed. The primary provisional panel is genome-derived (12 distinct
  amplicons); the supplied ssrRNA panel (10 distinct amplicons) is retained as a
  sensitivity because it omits two variants present in the same archive's genomes.
  Extra ASVs are unmatched to that reference, not established
  sequencing errors.
- Platform comparisons include hypothetical paired and independent-library
  analyses. Neither significance nor profile similarity determines which
  laboratory scenario occurred. Bootstrap intervals are exploratory with n=5.
- ASV-table rarefaction, when possible, is a separate depth diagnostic. It does
  not replace raw-input depth-controlled denoising or independent validation.

The original full-input Almaviva run is retained in `almaviva_provisional_v1` and
is not mixed into the common-input method comparison. Historical-versus-revised
Almaviva comparisons are internal and are not part of this manuscript benchmark.
