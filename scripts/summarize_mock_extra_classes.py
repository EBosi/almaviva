#!/usr/bin/env python3
"""Summarize extra-ASV classifications across benchmark runs."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


def load_metrics(path: Path) -> dict[str, str]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        return {row[0]: row[1] for row in reader}


def load_extra_counts(path: Path) -> Counter[str]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return Counter(row["category"] for row in reader)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-tsv", type=Path, required=True)
    parser.add_argument(
        "--run",
        action="append",
        nargs=4,
        metavar=("RUN_ID", "MARKER", "METRICS_TSV", "EXTRA_CLASSES_TSV"),
        required=True,
        help="Run identifier, marker label, metrics TSV, extra-classification TSV",
    )
    args = parser.parse_args()

    rows = []
    for run_id, marker, metrics_path, extras_path in args.run:
        metrics = load_metrics(Path(metrics_path))
        counts = load_extra_counts(Path(extras_path))
        rows.append(
            {
                "run_id": run_id,
                "marker": marker,
                "expected_asvs": metrics["expected_asvs"],
                "observed_asvs": metrics["observed_asvs"],
                "tp": metrics["tp"],
                "fp": metrics["fp"],
                "fn": metrics["fn"],
                "precision": metrics["precision"],
                "recall": metrics["recall"],
                "f1": metrics["f1"],
                "quasi_match": counts.get("quasi_match", 0),
                "truncation_variant": counts.get("truncation_variant", 0),
                "low_abundance_spurious": counts.get("low_abundance_spurious", 0),
                "contamination_or_other": counts.get("contamination_or_other", 0),
            }
        )

    with args.output_tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
