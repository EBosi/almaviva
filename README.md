# Almaviva

`almaviva` is a modern trim recommendation engine for amplicon sequencing workflows.
It is designed as a robust, explainable, benchmark-driven successor to FIGARO.

## Goals

- survive messy real-world FASTQ inputs without random crashes
- support modern Python and reproducible packaging
- explain every recommendation instead of returning opaque scores
- benchmark better than FIGARO on stability, speed, and downstream usefulness

## Planned Commands

- `almaviva diagnose`: inspect a dataset before recommending trim values
- `almaviva recommend`: compute trim recommendations with multiple ranking modes
- `almaviva benchmark`: compare Almaviva against baseline tools on fixed datasets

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

