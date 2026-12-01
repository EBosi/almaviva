#!/usr/bin/env python3
"""Classify non-reference ASVs from a mock-community benchmark run."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


COMP = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMP)[::-1]


def edit_distance(a: str, b: str, *, max_distance: int) -> int:
    if abs(len(a) - len(b)) > max_distance:
        return max_distance + 1
    previous = list(range(len(b) + 1))
    for i, char_a in enumerate(a, start=1):
        current = [i]
        row_minimum = max_distance + 1
        for j, char_b in enumerate(b, start=1):
            substitution_cost = 0 if char_a == char_b else 1
            value = min(
                previous[j] + 1,
                current[j - 1] + 1,
                previous[j - 1] + substitution_cost,
            )
            current.append(value)
            row_minimum = min(row_minimum, value)
        previous = current
        if row_minimum > max_distance:
            return max_distance + 1
    return previous[-1]


def best_window_distance(sequence: str, reference: str, *, max_distance: int) -> tuple[int, int]:
    best = (max_distance + 1, 10**9)
    candidate_lengths = {len(sequence) - 1, len(sequence), len(sequence) + 1}
    for window_length in sorted(
        length for length in candidate_lengths if 0 < length <= len(reference)
    ):
        for start in range(0, len(reference) - window_length + 1):
            window = reference[start : start + window_length]
            distance = edit_distance(sequence, window, max_distance=max_distance)
            candidate = (distance, abs(len(sequence) - window_length))
            if candidate < best:
                best = candidate
                if best == (0, 0):
                    return best
    return best


def load_truth(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = []
        for row in reader:
            rows.append(
                {
                    "feature_id": row["feature_id"],
                    "taxonomy": row.get("taxonomy", ""),
                    "sequence": row["sequence"].upper(),
                }
            )
    return rows


def load_asvs(
    path: Path,
    *,
    forward_trim: int | None,
    reverse_trim: int | None,
    forward_max_ee: float | None,
    reverse_max_ee: float | None,
) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = []
        for row in reader:
            if forward_trim is not None:
                if not (
                    int(float(row["forward_trim"])) == int(forward_trim)
                    and int(float(row["reverse_trim"])) == int(reverse_trim)
                    and abs(float(row["forward_max_ee"]) - float(forward_max_ee)) < 1e-9
                    and abs(float(row["reverse_max_ee"]) - float(reverse_max_ee)) < 1e-9
                ):
                    continue
            rows.append(row)
    return rows


def match_truth_indices(
    truth_rows: list[dict[str, str]],
    asv_rows: list[dict[str, str]],
) -> set[int]:
    matched_indices: set[int] = set()
    for truth_row in truth_rows:
        truth_orientations = (
            truth_row["sequence"],
            reverse_complement(truth_row["sequence"]),
        )
        for index, asv_row in enumerate(asv_rows):
            observed = asv_row["sequence"].upper()
            if any(
                observed == reference or observed in reference or reference in observed
                for reference in truth_orientations
            ):
                matched_indices.add(index)
    return matched_indices


def classify_extras(
    truth_rows: list[dict[str, str]],
    asv_rows: list[dict[str, str]],
    *,
    use_windows: bool,
    low_fraction_threshold: float,
    max_distance: int,
) -> list[dict[str, str | int | float]]:
    matched_indices = match_truth_indices(truth_rows, asv_rows)
    total_abundance = sum(int(row.get("abundance", 0)) for row in asv_rows) or 1
    output_rows: list[dict[str, str | int | float]] = []

    for index, asv_row in enumerate(asv_rows):
        if index in matched_indices:
            continue

        sequence = asv_row["sequence"].upper()
        abundance = int(asv_row.get("abundance", 0))
        fraction = abundance / total_abundance
        best_match: tuple[int, int, str, str, str] | None = None

        for truth_row in truth_rows:
            for orientation, reference in (
                ("fwd", truth_row["sequence"]),
                ("revcomp", reverse_complement(truth_row["sequence"])),
            ):
                if sequence in reference or reference in sequence:
                    candidate = (
                        0,
                        abs(len(sequence) - len(reference)),
                        truth_row["feature_id"],
                        truth_row["taxonomy"],
                        orientation,
                    )
                else:
                    if use_windows:
                        distance, length_delta = best_window_distance(
                            sequence,
                            reference,
                            max_distance=max_distance,
                        )
                    else:
                        distance = edit_distance(sequence, reference, max_distance=max_distance)
                        length_delta = abs(len(sequence) - len(reference))
                    candidate = (
                        distance,
                        length_delta,
                        truth_row["feature_id"],
                        truth_row["taxonomy"],
                        orientation,
                    )
                if best_match is None or candidate[:2] < best_match[:2]:
                    best_match = candidate

        assert best_match is not None
        distance, length_delta, feature_id, taxonomy, orientation = best_match
        if distance == 0 and length_delta > 0:
            category = "truncation_variant"
        elif distance <= 2:
            category = "quasi_match"
        elif fraction < low_fraction_threshold:
            category = "low_abundance_spurious"
        else:
            category = "contamination_or_other"

        output_rows.append(
            {
                "sequence": sequence,
                "abundance": abundance,
                "fraction": f"{fraction:.6f}",
                "length": len(sequence),
                "best_feature_id": feature_id,
                "best_taxonomy": taxonomy,
                "best_orientation": orientation,
                "best_edit_distance": distance,
                "length_delta": length_delta,
                "category": category,
            }
        )

    output_rows.sort(key=lambda row: (str(row["category"]), -int(row["abundance"])))
    return output_rows


def write_output(path: Path, rows: list[dict[str, str | int | float]]) -> Counter[str]:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return Counter(str(row["category"]) for row in rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth-tsv", type=Path, required=True)
    parser.add_argument("--asvs-tsv", type=Path, required=True)
    parser.add_argument("--output-tsv", type=Path, required=True)
    parser.add_argument("--forward-trim", type=int)
    parser.add_argument("--reverse-trim", type=int)
    parser.add_argument("--forward-max-ee", type=float)
    parser.add_argument("--reverse-max-ee", type=float)
    parser.add_argument("--use-windows", action="store_true")
    parser.add_argument("--low-fraction-threshold", type=float, default=0.001)
    parser.add_argument("--max-distance", type=int, default=10)
    args = parser.parse_args()

    truth_rows = load_truth(args.truth_tsv)
    asv_rows = load_asvs(
        args.asvs_tsv,
        forward_trim=args.forward_trim,
        reverse_trim=args.reverse_trim,
        forward_max_ee=args.forward_max_ee,
        reverse_max_ee=args.reverse_max_ee,
    )
    rows = classify_extras(
        truth_rows,
        asv_rows,
        use_windows=args.use_windows,
        low_fraction_threshold=args.low_fraction_threshold,
        max_distance=args.max_distance,
    )
    counts = write_output(args.output_tsv, rows)
    for category, count in sorted(counts.items()):
        print(f"{category}\t{count}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
