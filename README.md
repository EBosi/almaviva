# Almaviva

`almaviva` is a modern trim recommendation engine for amplicon sequencing workflows.
It is designed as a robust and explainable helper for choosing starter trimming parameters.

## Goals

- survive messy real-world FASTQ inputs without random crashes
- support modern Python and reproducible packaging
- explain every recommendation instead of returning opaque scores

## TODO

- keep Almaviva optimized for downstream DADA2 performance, not only internal heuristic scores
- add explicit support for multiple sequencing quality profiles and benchmark them separately:
  - Illumina standard
  - Illumina binned
  - AVITI

## Planned Commands

- `almaviva diagnose`: inspect a dataset before recommending trim values
- `almaviva recommend`: compute trim recommendations with multiple ranking modes

## Repository Layout

```text
almaviva/
  src/almaviva/
    config.py
    cli.py
    models.py
    qc.py
    reporting.py
    scoring.py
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
