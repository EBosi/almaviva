#!/usr/bin/env python3
"""Create per-run workspaces for marker-gene mock benchmarks."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def _symlink_or_replace(source: Path, target: Path) -> None:
    target.unlink(missing_ok=True)
    target.symlink_to(source)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--raw-dir", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    args = parser.parse_args()

    manifest = json.loads(args.manifest.read_text())
    args.output_root.mkdir(parents=True, exist_ok=True)

    for item in manifest:
        run_id = item["run_accession"]
        run_dir = args.output_root / run_id
        input_dir = run_dir / "input"
        input_dir.mkdir(parents=True, exist_ok=True)

        ftp_files = item.get("fastq_ftp", [])
        for index, _ in enumerate(ftp_files, start=1):
            source = args.raw_dir / f"{run_id}_{index}.fastq.gz"
            target = input_dir / f"{run_id}_R{index}.fastq.gz"
            if source.exists():
                _symlink_or_replace(source, target)

        (run_dir / "metadata.json").write_text(json.dumps(item, indent=2), encoding="utf-8")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
