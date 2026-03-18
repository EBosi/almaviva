"""Dataset profiling helpers.

This file intentionally starts small. The first milestone is a stable interface
that we can later connect to a real FASTQ parser and benchmark harness.
"""

from __future__ import annotations

from pathlib import Path

from .models import DatasetProfile, DatasetWarning

FASTQ_SUFFIXES = (
    ".fastq",
    ".fq",
    ".fastq.gz",
    ".fq.gz",
)


def find_fastq_files(input_path: str | Path) -> list[Path]:
    path = Path(input_path)
    if not path.exists():
        raise FileNotFoundError(f"Input path not found: {path}")
    if not path.is_dir():
        raise NotADirectoryError(f"Input path is not a directory: {path}")
    return sorted(
        file_path
        for file_path in path.iterdir()
        if file_path.is_file() and any(file_path.name.endswith(suffix) for suffix in FASTQ_SUFFIXES)
    )


def infer_profile(
    input_path: str | Path,
    *,
    primers_already_trimmed: bool = False,
) -> DatasetProfile:
    fastq_files = find_fastq_files(input_path)
    if not fastq_files:
        raise ValueError("No FASTQ files found in the input directory.")

    forward_files = [path for path in fastq_files if "_R1" in path.name or "_r1" in path.name]
    reverse_files = [path for path in fastq_files if "_R2" in path.name or "_r2" in path.name]
    paired = bool(forward_files and reverse_files)

    warnings: list[DatasetWarning] = []
    if len(forward_files) != len(reverse_files):
        warnings.append(
            DatasetWarning(
                code="unbalanced_pairs",
                message="The dataset does not contain the same number of forward and reverse files.",
                severity="error",
            )
        )
    if not paired:
        warnings.append(
            DatasetWarning(
                code="single_end_or_unknown_naming",
                message="Could not confidently infer paired-end naming from filenames.",
            )
        )

    # Length detection is a placeholder until the streaming FASTQ parser lands.
    # We keep these values explicit so the CLI and report format are already stable.
    profile = DatasetProfile(
        sample_count=max(len(forward_files), len(reverse_files), len(fastq_files)),
        forward_read_count=len(forward_files),
        reverse_read_count=len(reverse_files),
        paired=paired,
        read_length_min=0,
        read_length_max=0,
        quality_binned=False,
        primers_already_trimmed=primers_already_trimmed,
        warnings=warnings,
    )
    return profile

