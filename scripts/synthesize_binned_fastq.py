#!/usr/bin/env python3
"""Create synthetic Illumina-binned FASTQ copies from Phred33 inputs."""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

from almaviva.quality_profiles import bin_phred33_quality_string

FASTQ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz")


def _iter_fastq_files(input_dir: Path) -> list[Path]:
    return sorted(
        path
        for path in input_dir.iterdir()
        if path.is_file() and any(path.name.endswith(suffix) for suffix in FASTQ_SUFFIXES)
    )


def _open_text(path: Path, mode: str):
    if path.name.endswith(".gz"):
        return gzip.open(path, mode, encoding="utf-8")
    return path.open(mode, encoding="utf-8")


def _rewrite_fastq(input_path: Path, output_path: Path) -> tuple[int, set[int], set[int]]:
    read_count = 0
    original_qscores: set[int] = set()
    binned_qscores: set[int] = set()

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

            binned_quality = bin_phred33_quality_string(quality)
            original_qscores.update(ord(symbol) - 33 for symbol in quality)
            binned_qscores.update(ord(symbol) - 33 for symbol in binned_quality)

            dst.write(header)
            dst.write(sequence)
            dst.write(plus)
            dst.write(f"{binned_quality}\n")
            read_count += 1

    return read_count, original_qscores, binned_qscores


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Create a synthetic Illumina-binned FASTQ copy from a Phred33 dataset."
    )
    parser.add_argument("--input-dir", type=Path, required=True, help="Directory with FASTQ files.")
    parser.add_argument("--output-dir", type=Path, required=True, help="Directory for binned outputs.")
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    files = _iter_fastq_files(args.input_dir)
    if not files:
        raise ValueError("No FASTQ files found in the input directory.")

    total_reads = 0
    original_qscores: set[int] = set()
    binned_qscores: set[int] = set()

    for input_path in files:
        output_path = args.output_dir / input_path.name
        read_count, file_original_qscores, file_binned_qscores = _rewrite_fastq(input_path, output_path)
        total_reads += read_count
        original_qscores.update(file_original_qscores)
        binned_qscores.update(file_binned_qscores)

    print(f"files={len(files)} reads={total_reads}")
    print(f"original_qscores={sorted(original_qscores)}")
    print(f"binned_qscores={sorted(binned_qscores)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
