#!/usr/bin/env python3
"""Keep only paired FASTQ reads that match the modal length in each mate."""

from __future__ import annotations

import argparse
import gzip
from collections import Counter
from pathlib import Path
from typing import Iterator, TextIO


FastqRecord = tuple[str, str, str, str]


def _open_text(path: Path, mode: str) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, mode + "t", encoding="utf-8")
    return path.open(mode, encoding="utf-8")


def _temporary_output_path(path: Path) -> Path:
    if path.suffix == ".gz":
        return path.with_name(path.stem + ".tmp.gz")
    return path.with_name(path.name + ".tmp")


def _iter_fastq(path: Path) -> Iterator[FastqRecord]:
    with _open_text(path, "r") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline()
            plus = handle.readline()
            quality = handle.readline()
            if not sequence or not plus or not quality:
                raise ValueError(f"Incomplete FASTQ record in {path}.")
            yield header, sequence, plus, quality


def _modal_length(path: Path) -> tuple[int, Counter[int]]:
    counts: Counter[int] = Counter()
    for _, sequence, _, _ in _iter_fastq(path):
        counts[len(sequence.rstrip())] += 1
    if not counts:
        raise ValueError(f"No reads found in {path}.")
    mode_length = max(counts.items(), key=lambda item: (item[1], item[0]))[0]
    return mode_length, counts


def _write_filtered(
    forward_in: Path,
    reverse_in: Path,
    forward_out: Path,
    reverse_out: Path,
    *,
    forward_length: int,
    reverse_length: int,
) -> tuple[int, int]:
    kept = 0
    total = 0
    forward_out.parent.mkdir(parents=True, exist_ok=True)
    reverse_out.parent.mkdir(parents=True, exist_ok=True)
    forward_tmp = _temporary_output_path(forward_out)
    reverse_tmp = _temporary_output_path(reverse_out)
    with _open_text(forward_tmp, "w") as f_out, _open_text(reverse_tmp, "w") as r_out:
        for forward_record, reverse_record in zip(_iter_fastq(forward_in), _iter_fastq(reverse_in), strict=True):
            total += 1
            forward_seq = forward_record[1].rstrip()
            reverse_seq = reverse_record[1].rstrip()
            if len(forward_seq) != forward_length or len(reverse_seq) != reverse_length:
                continue
            kept += 1
            f_out.writelines(forward_record)
            r_out.writelines(reverse_record)
    forward_tmp.replace(forward_out)
    reverse_tmp.replace(reverse_out)
    return kept, total


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--forward-in", required=True, type=Path)
    parser.add_argument("--reverse-in", required=True, type=Path)
    parser.add_argument("--forward-out", required=True, type=Path)
    parser.add_argument("--reverse-out", required=True, type=Path)
    args = parser.parse_args()

    forward_mode, forward_counts = _modal_length(args.forward_in)
    reverse_mode, reverse_counts = _modal_length(args.reverse_in)
    kept, total = _write_filtered(
        args.forward_in,
        args.reverse_in,
        args.forward_out,
        args.reverse_out,
        forward_length=forward_mode,
        reverse_length=reverse_mode,
    )

    print(
        (
            f"forward_mode={forward_mode} reverse_mode={reverse_mode} "
            f"kept_pairs={kept} total_pairs={total} "
            f"forward_mode_count={forward_counts[forward_mode]} "
            f"reverse_mode_count={reverse_counts[reverse_mode]}"
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
