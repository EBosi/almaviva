# Almaviva

`almaviva` is a modern trim recommendation engine for amplicon sequencing workflows.
It is designed as a robust, explainable, benchmark-driven successor to FIGARO.

## Goals

- survive messy real-world FASTQ inputs without random crashes
- support modern Python and reproducible packaging
- explain every recommendation instead of returning opaque scores
- benchmark better than FIGARO on stability, speed, and downstream usefulness

## TODO

- keep Almaviva optimized for downstream DADA2 performance, not only internal heuristic scores
- add explicit support for multiple sequencing quality profiles and benchmark them separately:
  - Illumina standard
  - Illumina binned
  - AVITI

## Planned Commands

- `almaviva diagnose`: inspect a dataset before recommending trim values
- `almaviva recommend`: compute trim recommendations with multiple ranking modes
- `almaviva benchmark`: compare Almaviva against baseline tools on fixed datasets

## Current Benchmark

`almaviva benchmark` currently compares the best Almaviva recommendation
against a fixed legacy baseline (`240/190`, `maxEE 2/2` for paired-end data)
and reports:

- profiling runtime
- recommendation runtime
- winning recommendation
- baseline evaluation
- score, retention, and overlap deltas

If you already have observed DADA2 outcomes, you can pass `--dada2-results`
with a `csv`, `tsv`, or `json` file containing rows with at least:

- `source_tool`
- `forward_trim`
- `reverse_trim`
- `forward_max_ee`
- `reverse_max_ee`
- `input_reads`
- `nonchim_reads`
- `asvs`

Use `source_tool` to tag rows such as `almaviva`, `figaro`, or `manual` so the
benchmark can report the best observed result per tool.

## DADA2-Only Truth Benchmark

For serious evaluation, Almaviva should be benchmarked against mock communities
with known expected sequences. The benchmark direction for this project is
explicitly DADA2-centric and ASV-centric:

- use mock datasets with sequence-level ground truth
- compare observed non-chimeric ASVs against expected reference ASVs (`ASV-ref`)
- do not optimize against OTU-style targets

`almaviva benchmark` now supports:

- `--dada2-results`: per-parameter DADA2 summary metrics
- `--dada2-asvs`: per-parameter ASV sequence table
- `--ground-truth`: expected ASV sequences as `tsv`, `csv`, `json`, `fa`, `fasta`, or `fna`

The current truth metrics are:

- `TP`
- `FP`
- `FN`
- `precision`
- `recall`
- `F1`

Expected `ground_truth.tsv` example:

```text
sequence
ACGT...
TGCA...
```

Expected `ground_truth.fasta` example:

```text
>asv1
ACGT...
>asv2
TGCA...
```

Expected `dada2_asvs.tsv` example:

```text
forward_trim	reverse_trim	forward_max_ee	reverse_max_ee	primer_strategy	sequence	abundance
248	183	1.2	1.2	trimleft	ACGT...	1234
```

## Repository Layout

```text
almaviva/
  src/almaviva/
    cli.py
    config.py
    models.py
    qc.py
    scoring.py
    reporting.py
  tests/
```

## Development

Create a virtual environment, install the package in editable mode, and run tests:

```powershell
python -m pip install -e .[dev]
pytest
```

## Design Principles

- streaming-first where practical
- explicit warnings and validation results
- deterministic defaults
- top-N recommendations instead of a single opaque winner
- clear separation between data loading, QC, scoring, and reporting
