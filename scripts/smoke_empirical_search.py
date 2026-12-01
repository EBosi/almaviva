#!/usr/bin/env python3
"""Reproducible synthetic multi-sample smoke check; not a biological benchmark."""
import argparse
import json
from pathlib import Path
import tempfile
import time

from almaviva.models import AssayContext, selection_summary
from almaviva.qc import infer_profile
from almaviva.retention import PairedRetentionEstimator
from almaviva.search import SearchConfig, empirical_search


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="almaviva_search_") as directory:
        root = Path(directory)
        for sample in range(3):
            for direction in (1, 2):
                records = []
                for i in range(200):
                    tail_start = 100 + (i % 30)
                    quality = ("I" * tail_start + chr(33 + 10 + sample * 5) * (150 - tail_start)
                               if direction == 2 else "I" * 150)
                    records.append(f"@pair{i}/{direction}\n{'ACGT' * 37 + 'AC'}\n+\n{quality}\n")
                (root / f"sample{sample}_R{direction}.fastq").write_text("".join(records))
        profile = infer_profile(root, primers_already_trimmed=True, quality_encoding="phred33")
        profile.assay = AssayContext(amplicon_length=230, amplicon_length_max=240)
        estimator = PairedRetentionEstimator.from_directory(root, sample_pairs=200,
                                                            sampling="reservoir", seed=42)
        start = time.monotonic()
        candidates, search = empirical_search(profile, estimator, minimum_overlap=20,
                                               config=SearchConfig())
        result = {"data": "synthetic; 3 file-pair units, 200 pairs each, 150 bp; no biological truth",
                  "elapsed_search_seconds": time.monotonic() - start,
                  "search": search, "selection": selection_summary(candidates),
                  "recommendations": [c.to_dict() for c in candidates]}
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps({"elapsed_search_seconds": result["elapsed_search_seconds"],
                          "search": search, "selection": result["selection"]}, indent=2))


if __name__ == "__main__":
    main()
