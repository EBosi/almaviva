#!/usr/bin/env python3
"""Generate a compact validation report for synthetic binned FASTQ data."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
import shutil
import tempfile

import matplotlib.pyplot as plt
import pandas as pd

from almaviva.qc import find_fastq_files, infer_profile
from almaviva.quality_profiles import bin_phred33_quality_string
from almaviva.scoring import make_stub_recommendations


def _open_text(path: Path, mode: str):
    if path.name.endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8")
    return path.open(mode, encoding="utf-8")


def _synthesize_binned_copy(input_dir: Path, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for input_path in find_fastq_files(input_dir):
        output_path = output_dir / input_path.name
        with _open_text(input_path, "rt") as src, _open_text(output_path, "wt") as dst:
            while True:
                header = src.readline()
                if not header:
                    break
                sequence = src.readline()
                plus = src.readline()
                quality = src.readline().rstrip("\n")

                if not plus or len(sequence.rstrip("\n")) != len(quality):
                    raise ValueError(f"Malformed FASTQ record detected in {input_path}")

                dst.write(header)
                dst.write(sequence)
                dst.write(plus)
                dst.write(f"{bin_phred33_quality_string(quality)}\n")


def _best_recommendation(profile):
    return make_stub_recommendations(profile, minimum_overlap=20)[0]


def _summary_rows(input_dir: Path, binned_dir: Path) -> list[dict[str, object]]:
    original_profile = infer_profile(input_dir, sample_reads=256)
    binned_profile = infer_profile(binned_dir, sample_reads=256)
    rows: list[dict[str, object]] = []
    for label, profile in (("original", original_profile), ("synthetic_binned", binned_profile)):
        recommendation = _best_recommendation(profile)
        forward = profile.forward_summary
        reverse = profile.reverse_summary
        rows.append(
            {
                "dataset": label,
                "quality_profile_type": profile.quality_profile_type,
                "forward_quality_values": forward.quality_value_count if forward else 0,
                "reverse_quality_values": reverse.quality_value_count if reverse else 0,
                "forward_mean_quality": round(forward.mean_quality, 2) if forward else 0.0,
                "reverse_mean_quality": round(reverse.mean_quality, 2) if reverse else 0.0,
                "forward_tail_mean_quality": round(forward.tail_mean_quality, 2) if forward else 0.0,
                "reverse_tail_mean_quality": round(reverse.tail_mean_quality, 2) if reverse else 0.0,
                "balanced_forward_trim": recommendation.forward_trim,
                "balanced_reverse_trim": recommendation.reverse_trim,
                "balanced_forward_max_ee": recommendation.forward_max_expected_error,
                "balanced_reverse_max_ee": recommendation.reverse_max_expected_error,
            }
        )
    return rows


def _plot_validation(input_dir: Path, binned_dir: Path, output_path: Path) -> None:
    original = infer_profile(input_dir, sample_reads=256)
    binned = infer_profile(binned_dir, sample_reads=256)
    original_rec = _best_recommendation(original)
    binned_rec = _best_recommendation(binned)

    fig, axes = plt.subplots(2, 2, figsize=(11, 8))

    axes[0, 0].plot(original.forward_summary.cycle_mean_quality, label="Original", linewidth=2)
    axes[0, 0].plot(binned.forward_summary.cycle_mean_quality, label="Synthetic binned", linewidth=2)
    axes[0, 0].axvline(original_rec.forward_trim, color="#444444", linestyle="--", alpha=0.6)
    axes[0, 0].axvline(binned_rec.forward_trim, color="#cc5500", linestyle="--", alpha=0.6)
    axes[0, 0].set_title("Forward mean quality by cycle")
    axes[0, 0].set_xlabel("Cycle")
    axes[0, 0].set_ylabel("Q score")
    axes[0, 0].legend()

    axes[0, 1].plot(original.reverse_summary.cycle_mean_quality, label="Original", linewidth=2)
    axes[0, 1].plot(binned.reverse_summary.cycle_mean_quality, label="Synthetic binned", linewidth=2)
    axes[0, 1].axvline(original_rec.reverse_trim, color="#444444", linestyle="--", alpha=0.6)
    axes[0, 1].axvline(binned_rec.reverse_trim, color="#cc5500", linestyle="--", alpha=0.6)
    axes[0, 1].set_title("Reverse mean quality by cycle")
    axes[0, 1].set_xlabel("Cycle")
    axes[0, 1].set_ylabel("Q score")
    axes[0, 1].legend()

    qvalue_frame = pd.DataFrame(
        [
            {"dataset": "Original", "read": "Forward", "distinct_values": original.forward_summary.quality_value_count},
            {"dataset": "Synthetic binned", "read": "Forward", "distinct_values": binned.forward_summary.quality_value_count},
            {"dataset": "Original", "read": "Reverse", "distinct_values": original.reverse_summary.quality_value_count},
            {"dataset": "Synthetic binned", "read": "Reverse", "distinct_values": binned.reverse_summary.quality_value_count},
        ]
    )
    pivot_counts = qvalue_frame.pivot(index="read", columns="dataset", values="distinct_values")
    pivot_counts.plot(kind="bar", ax=axes[1, 0], rot=0, color=["#4c78a8", "#f58518"])
    axes[1, 0].set_title("Distinct quality values")
    axes[1, 0].set_ylabel("Count")

    rec_frame = pd.DataFrame(
        [
            {"dataset": "Original", "metric": "F trim", "value": original_rec.forward_trim},
            {"dataset": "Synthetic binned", "metric": "F trim", "value": binned_rec.forward_trim},
            {"dataset": "Original", "metric": "R trim", "value": original_rec.reverse_trim},
            {"dataset": "Synthetic binned", "metric": "R trim", "value": binned_rec.reverse_trim},
            {"dataset": "Original", "metric": "F maxEE", "value": original_rec.forward_max_expected_error},
            {"dataset": "Synthetic binned", "metric": "F maxEE", "value": binned_rec.forward_max_expected_error},
            {"dataset": "Original", "metric": "R maxEE", "value": original_rec.reverse_max_expected_error},
            {"dataset": "Synthetic binned", "metric": "R maxEE", "value": binned_rec.reverse_max_expected_error},
        ]
    )
    pivot_recs = rec_frame.pivot(index="metric", columns="dataset", values="value")
    pivot_recs.plot(kind="bar", ax=axes[1, 1], rot=0, color=["#4c78a8", "#f58518"])
    axes[1, 1].set_title("Balanced recommendation after binning")
    axes[1, 1].set_ylabel("Value")

    fig.suptitle("Synthetic Illumina-binned utility validation", fontsize=14)
    fig.tight_layout()
    fig.savefig(output_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def _write_markdown_table(rows: list[dict[str, object]], output_path: Path) -> None:
    frame = pd.DataFrame(rows)
    output_path.write_text(frame.to_markdown(index=False) + "\n", encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description="Validate the synthetic binned FASTQ utility.")
    parser.add_argument("--input-dir", type=Path, required=True, help="Original FASTQ directory.")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for report artifacts.")
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="almaviva_binned_validation_") as temp_dir:
        binned_dir = Path(temp_dir) / "synthetic_binned"
        _synthesize_binned_copy(args.input_dir, binned_dir)

        rows = _summary_rows(args.input_dir, binned_dir)
        pd.DataFrame(rows).to_csv(args.output_dir / "binned_utility_summary.tsv", sep="\t", index=False)
        _write_markdown_table(rows, args.output_dir / "binned_utility_summary.md")
        _plot_validation(args.input_dir, binned_dir, args.output_dir / "binned_utility_validation.png")

        persistent_binned_dir = args.output_dir / "synthetic_binned_preview"
        if persistent_binned_dir.exists():
            shutil.rmtree(persistent_binned_dir)
        shutil.copytree(binned_dir, persistent_binned_dir)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
