#!/usr/bin/env python3
"""Inventory local inputs and audit historical tables without changing them.

Run from the repository with PYTHONPATH=src python scripts/audit_project.py.
QC samples the first N records of each FASTQ; it is not a full integrity check.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import platform
import re
import subprocess

from almaviva.qc import _sample_read_summary, find_fastq_files


def write_tsv(path, rows, columns):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--output", type=Path)
    parser.add_argument("--sample-reads", type=int, default=2000)
    args = parser.parse_args()
    if args.sample_reads <= 0:
        parser.error("--sample-reads must be positive")
    repo = Path(__file__).resolve().parents[1]
    output = args.output or args.workspace / "review" / "2026-10-22"
    output.mkdir(parents=True, exist_ok=True)
    manifest, profiles = [], []
    for technology, directory in (("AVITI", "AVITI"), ("MiSeq", "miseq/Fastq"), ("NextSeq", "nextseq")):
        for path in find_fastq_files(args.workspace / directory):
            sample = re.search(r"(Mock\d+|NegCtrl)", path.name)
            direction = re.search(r"_R([12])_", path.name)
            summary = _sample_read_summary([path], sample_reads=args.sample_reads)
            row = {
                "technology": technology,
                "sample_label": sample.group(1) if sample else "unknown",
                "direction": direction.group(1) if direction else "unknown",
                "path": str(path.relative_to(args.workspace)),
                "bytes": path.stat().st_size,
                "sampled_reads": summary.sampled_reads if summary else 0,
                "length_min": summary.length_min if summary else "",
                "length_max": summary.length_max if summary else "",
                "mean_quality": summary.mean_quality if summary else "",
                "tail_mean_quality": summary.tail_mean_quality if summary else "",
                "inferred_encoding": summary.quality_encoding if summary else "",
            }
            manifest.append(row)
            profiles.append({**row, "summary": asdict(summary) if summary else None})
    write_tsv(output / "input_manifest.tsv", manifest, list(manifest[0]))
    (output / "sampled_qc.json").write_text(json.dumps(profiles, indent=2) + "\n")

    issues = []
    files = sorted((repo / "manuscript/figures").rglob("*.tsv"))
    for path in files:
        with path.open(newline="") as handle:
            for line, row in enumerate(csv.DictReader(handle, delimiter="\t"), 2):
                flags = []
                l1 = row.get("l1_fraction_distance", "")
                if l1 and float(l1) > 2 + 1e-8:
                    flags.append("L1_fraction_distance_above_2")
                if all(row.get(k) not in (None, "") for k in ("tp", "fn", "expected_asvs")):
                    if float(row["tp"]) + float(row["fn"]) != float(row["expected_asvs"]):
                        flags.append("TP_plus_FN_differs_from_expected_ASVs")
                for flag in flags:
                    issues.append({"path": str(path.relative_to(repo)), "line": line,
                                   "dataset": row.get("mock_id", row.get("dataset", "")),
                                   "tool": row.get("tool", ""), "issue": flag})
    write_tsv(output / "historical_table_issues.tsv", issues,
              ["path", "line", "dataset", "tool", "issue"])
    # A dirty checkout requires source hashes in addition to the base commit.
    sources = sorted((repo / "src").rglob("*.py")) + [Path(__file__).resolve()]
    provenance = {
        "python": platform.python_version(), "sample_reads_per_file": args.sample_reads,
        "sampling": "first N records; no full-file counts, pair-ID or gzip CRC verification",
        "base_commit": subprocess.check_output(["git", "-C", str(repo), "rev-parse", "HEAD"], text=True).strip(),
        "source_sha256": {str(p.relative_to(repo)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
        "historical_tables_sha256": {str(p.relative_to(repo)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
    }
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"{len(manifest)} FASTQs; {len(issues)} historical table flags; output: {output}")


if __name__ == "__main__":
    main()
