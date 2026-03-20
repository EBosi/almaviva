#!/usr/bin/env python3
"""Derive amplicon-region truth sequences from full-length references and primers."""

from __future__ import annotations

import argparse
import re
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

COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def primer_to_regex(primer: str) -> str:
    try:
        return "".join(IUPAC[base] for base in primer.upper())
    except KeyError as exc:
        raise ValueError(f"Unsupported primer base: {exc.args[0]}") from exc


def load_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name: str | None = None
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks).upper()))
                name = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks).upper()))
    return records


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references", required=True, type=Path)
    parser.add_argument("--forward-primer", required=True)
    parser.add_argument("--reverse-primer", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument(
        "--exclude-primers",
        action="store_true",
        help="Write only the internal amplicon sequence, excluding primer sites.",
    )
    args = parser.parse_args()

    forward_pattern = re.compile(primer_to_regex(args.forward_primer))
    reverse_rc = reverse_complement(args.reverse_primer.upper())
    reverse_pattern = re.compile(primer_to_regex(reverse_rc))

    written = 0
    with args.output.open("w", encoding="utf-8") as out_handle:
        for name, sequence in load_fasta(args.references):
            forward_match = forward_pattern.search(sequence)
            if forward_match is None:
                continue
            reverse_match = reverse_pattern.search(sequence, forward_match.end())
            if reverse_match is None:
                continue
            start = forward_match.end() if args.exclude_primers else forward_match.start()
            end = reverse_match.start() if args.exclude_primers else reverse_match.end()
            amplicon = sequence[start:end]
            if not amplicon:
                continue
            written += 1
            out_handle.write(f">{name}\n{amplicon}\n")

    print(f"written={written}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
