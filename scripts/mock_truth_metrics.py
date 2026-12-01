#!/usr/bin/env python3
"""Truth-aware metrics and expected-vs-observed plots for mock-community runs."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import hashlib
import json

import matplotlib.pyplot as plt

from almaviva.truth import ExpectedFeature, ObservedFeature, evaluate_truth


def _load_expected_features(path: Path) -> list[ExpectedFeature]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = []
        for row in reader:
            rows.append(
                ExpectedFeature(
                    feature_id=row["feature_id"],
                    sequence=row["sequence"].upper(),
                    expected_abundance=float(row["expected_abundance"]),
                    taxonomy=row.get("taxonomy", ""),
                )
            )
    return rows


def _load_observed_features(
    path: Path,
    *,
    forward_trim: int,
    reverse_trim: int,
    forward_max_ee: float,
    reverse_max_ee: float,
) -> list[ObservedFeature]:
    rows: list[ObservedFeature] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = set(reader.fieldnames or [])
        parameter_columns = {"forward_trim", "reverse_trim", "forward_max_ee", "reverse_max_ee"}
        if not {"sequence", "abundance"}.issubset(columns):
            raise ValueError("Observed TSV requires sequence and abundance columns.")
        if columns & parameter_columns and not parameter_columns.issubset(columns):
            raise ValueError("Observed TSV contains an incomplete parameter key.")
        for row in reader:
            has_param_columns = {
                "forward_trim",
                "reverse_trim",
                "forward_max_ee",
                "reverse_max_ee",
            }.issubset(row.keys())
            if has_param_columns:
                if not (
                    int(float(row["forward_trim"])) == int(forward_trim)
                    and int(float(row["reverse_trim"])) == int(reverse_trim)
                    and abs(float(row["forward_max_ee"]) - float(forward_max_ee)) < 1e-9
                    and abs(float(row["reverse_max_ee"]) - float(reverse_max_ee)) < 1e-9
                ):
                    continue
            rows.append(
                ObservedFeature(
                    sequence=row["sequence"].upper(),
                    abundance=float(row.get("abundance", 0.0)),
                )
            )
    if parameter_columns.issubset(columns) and not rows:
        raise ValueError("No observed rows match the requested parameters; use a run-specific "
                         "empty ASV table without parameter columns for an empty biological result.")
    return rows


def _write_metrics(path: Path, metrics: dict[str, float]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key, value in metrics.items():
            writer.writerow([key, value])


def _write_relative_abundance(path: Path, rows: list[dict[str, float | str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["feature_id", "feature_ids", "sequence", "taxonomy", "kind",
                        "expected_fraction", "observed_fraction"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows({**row, "feature_ids": json.dumps(row["feature_ids"])} for row in rows)


def _plot_expected_vs_observed(path: Path, rows: list[dict[str, float | str]], *, title: str) -> None:
    labels = [str(row["feature_id"]) for row in rows]
    expected = [float(row["expected_fraction"]) for row in rows]
    observed = [float(row["observed_fraction"]) for row in rows]
    positions = list(range(len(labels)))

    fig, ax = plt.subplots(figsize=(max(8, len(labels) * 0.55), 4.8))
    width = 0.38
    ax.bar([item - width / 2 for item in positions], expected, width=width, label="Expected", color="#4c78a8")
    ax.bar([item + width / 2 for item in positions], observed, width=width, label="Observed", color="#f58518")
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, rotation=45, ha="right")
    ax.set_ylabel("Relative abundance")
    ax.set_title(title)
    ax.legend()
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expected-tsv", type=Path, required=True)
    parser.add_argument("--dada2-asvs", type=Path, required=True)
    parser.add_argument("--forward-trim", type=int, required=True)
    parser.add_argument("--reverse-trim", type=int, required=True)
    parser.add_argument("--forward-max-ee", type=float, required=True)
    parser.add_argument("--reverse-max-ee", type=float, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--title", default="Expected vs observed mock composition")
    parser.add_argument(
        "--match-mode",
        choices=("exact", "exact_or_subsequence"),
        default="exact",
    )
    args = parser.parse_args()

    if any((args.output_dir / name).exists() for name in
           ("truth_metrics.tsv", "expected_vs_observed.tsv", "metrics_provenance.json")):
        parser.error("Metrics outputs already exist: choose a new output directory.")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    expected = _load_expected_features(args.expected_tsv)
    observed = _load_observed_features(
        args.dada2_asvs,
        forward_trim=args.forward_trim,
        reverse_trim=args.reverse_trim,
        forward_max_ee=args.forward_max_ee,
        reverse_max_ee=args.reverse_max_ee,
    )
    metrics, rows = evaluate_truth(expected, observed, match_mode=args.match_mode)
    metadata = {
        "metrics_version": metrics["metrics_version"],
        "match_mode": args.match_mode,
        "composition_scope": metrics["composition_scope"],
        "parameters": {key: getattr(args, key) for key in
                       ("forward_trim", "reverse_trim", "forward_max_ee", "reverse_max_ee")},
        "inputs": {str(path.resolve()): hashlib.sha256(path.read_bytes()).hexdigest()
                   for path in (args.expected_tsv, args.dada2_asvs)},
    }
    (args.output_dir / "metrics_provenance.json").write_text(json.dumps(metadata, indent=2) + "\n")

    _write_metrics(args.output_dir / "truth_metrics.tsv", metrics)
    _write_relative_abundance(args.output_dir / "expected_vs_observed.tsv", rows)
    _plot_expected_vs_observed(
        args.output_dir / "expected_vs_observed.png",
        rows,
        title=args.title,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
