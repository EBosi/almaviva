#!/usr/bin/env python3
"""Build amplicon-level truth tables from full-length mock references."""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "[AG]",
    "Y": "[CT]",
    "S": "[GC]",
    "W": "[AT]",
    "K": "[GT]",
    "M": "[AC]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGT]",
}
COMP = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def regex_for(primer: str) -> re.Pattern[str]:
    return re.compile("".join(IUPAC[base] for base in primer.upper()))


def reverse_complement(sequence: str) -> str:
    return sequence.upper().translate(COMP)[::-1]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-tsv", type=Path, required=True)
    parser.add_argument("--output-tsv", type=Path, required=True)
    parser.add_argument("--forward-primer", required=True)
    parser.add_argument("--reverse-primer", required=True)
    parser.add_argument(
        "--keep-primers",
        action="store_true",
        help="Keep primer sequences in the exported truth instead of trimming them away.",
    )
    args = parser.parse_args()

    rf = regex_for(args.forward_primer)
    rr = regex_for(reverse_complement(args.reverse_primer))

    aggregated: dict[str, dict[str, object]] = defaultdict(
        lambda: {"expected_abundance": 0.0, "feature_ids": [], "taxonomy": []}
    )

    with args.input_tsv.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            sequence = row["sequence"].upper()
            match_f = rf.search(sequence)
            match_r = rr.search(sequence)
            if not match_f or not match_r or match_r.start() <= match_f.end():
                raise ValueError(f"Could not extract amplicon for {row['feature_id']}")

            if args.keep_primers:
                amplicon = sequence[match_f.start() : match_r.end()]
            else:
                amplicon = sequence[match_f.end() : match_r.start()]

            slot = aggregated[amplicon]
            slot["expected_abundance"] = float(slot["expected_abundance"]) + float(row["expected_abundance"])
            slot["feature_ids"].append(row["feature_id"])
            taxonomy = row.get("taxonomy", "")
            if taxonomy:
                slot["taxonomy"].append(taxonomy)

    args.output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with args.output_tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["feature_id", "sequence", "expected_abundance", "taxonomy"],
            delimiter="\t",
        )
        writer.writeheader()
        for index, (sequence, meta) in enumerate(sorted(aggregated.items()), start=1):
            feature_ids = list(meta["feature_ids"])
            taxonomies = list(dict.fromkeys(meta["taxonomy"]))
            writer.writerow(
                {
                    "feature_id": "|".join(feature_ids) if len(feature_ids) > 1 else feature_ids[0],
                    "sequence": sequence,
                    "expected_abundance": f"{float(meta['expected_abundance']):.10g}",
                    "taxonomy": " | ".join(taxonomies),
                }
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
