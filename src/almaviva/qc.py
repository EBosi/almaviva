"""Dataset profiling helpers.

This file intentionally starts small. The first milestone is a stable interface
that we can later connect to a real FASTQ parser and benchmark harness.
"""

from __future__ import annotations

import gzip
from collections import Counter
from pathlib import Path
import re

from .config import DEFAULT_FASTQ_SAMPLE_READS, DEFAULT_TAIL_WINDOW
from .models import DatasetProfile, DatasetWarning, ReadSummary
from .quality_profiles import is_plausibly_illumina_binned_qscores

FASTQ_SUFFIXES = (
    ".fastq",
    ".fq",
    ".fastq.gz",
    ".fq.gz",
)
PAIR_PATTERN = re.compile(r"(.+?)[._-][Rr]([12])(?:[._-]|$)")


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


def _sample_name_and_direction(file_path: Path) -> tuple[str, str] | None:
    match = PAIR_PATTERN.search(file_path.name)
    if not match:
        return None
    return match.group(1), match.group(2)


def _open_fastq(path: Path):
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("rt", encoding="utf-8", errors="replace")


def _guess_quality_encoding(quality_ascii_min: int, quality_ascii_max: int) -> str:
    if quality_ascii_min < 33:
        return "unknown"
    if quality_ascii_min < 59:
        return "phred33"
    if quality_ascii_max > 74:
        return "phred64"
    return "phred33"


def _percentile(values: list[int], percentile: float) -> float:
    if not values:
        return 0.0
    sorted_values = sorted(values)
    rank = int(round((len(sorted_values) - 1) * percentile))
    return float(sorted_values[max(0, min(rank, len(sorted_values) - 1))])


def _is_binned_quality(summaries: list[ReadSummary]) -> bool:
    if not summaries:
        return False
    observed_qscores = sorted(
        {qscore for summary in summaries for qscore in summary.quality_qscore_values}
    )
    if not observed_qscores:
        return False
    if max(summary.quality_value_count for summary in summaries) > 8:
        return False
    return is_plausibly_illumina_binned_qscores(observed_qscores)


def _detect_quality_profile_type(
    file_paths: list[Path],
    *,
    quality_encoding: str | None,
    quality_binned: bool,
) -> str:
    joined_names = " ".join(path.name.lower() for path in file_paths)
    if "aviti" in joined_names or "elembio" in joined_names:
        return "aviti"
    if quality_encoding == "phred33" and quality_binned:
        return "illumina_binned"
    if quality_encoding == "phred33":
        return "illumina_standard"
    if quality_encoding == "phred64":
        return "legacy_phred64"
    return "unknown"


def _sample_read_summary(file_paths: list[Path], *, sample_reads: int,
                         quality_encoding: str = "auto") -> ReadSummary | None:
    if not file_paths:
        return None

    length_counts: Counter[int] = Counter()
    length_min: int | None = None
    length_max: int | None = None
    quality_ascii_min: int | None = None
    quality_ascii_max: int | None = None
    sampled_reads_total = 0
    quality_sum = 0.0
    quality_bases = 0
    tail_quality_sum = 0.0
    tail_quality_bases = 0
    cycle_quality_sums: list[float] = []
    cycle_quality_counts: list[int] = []
    cycle_quality_values: list[list[int]] = []
    observed_quality_values: set[int] = set()

    for file_path in file_paths:
        reads_from_file = 0
        with _open_fastq(file_path) as handle:
            while True:
                header = handle.readline()
                if not header:
                    break
                sequence = handle.readline().rstrip("\n")
                plus = handle.readline()
                quality = handle.readline().rstrip("\n")

                if (
                    not header.startswith("@")
                    or not plus.startswith("+")
                    or not sequence
                    or len(sequence) != len(quality)
                    or any(not 33 <= ord(symbol) <= 126 for symbol in quality)
                ):
                    raise ValueError(f"Malformed FASTQ record detected in {file_path}")

                read_length = len(sequence)
                length_counts[read_length] += 1
                length_min = read_length if length_min is None else min(length_min, read_length)
                length_max = read_length if length_max is None else max(length_max, read_length)
                sampled_reads_total += 1
                reads_from_file += 1

                for symbol in quality:
                    value = ord(symbol)
                    observed_quality_values.add(value)
                    quality_ascii_min = value if quality_ascii_min is None else min(
                        quality_ascii_min, value
                    )
                    quality_ascii_max = value if quality_ascii_max is None else max(
                        quality_ascii_max, value
                    )
                    quality_sum += value
                    quality_bases += 1

                for index, symbol in enumerate(quality):
                    while len(cycle_quality_sums) <= index:
                        cycle_quality_sums.append(0.0)
                        cycle_quality_counts.append(0)
                        cycle_quality_values.append([])
                    cycle_quality_sums[index] += ord(symbol)
                    cycle_quality_counts[index] += 1
                    cycle_quality_values[index].append(ord(symbol))

                tail = quality[-DEFAULT_TAIL_WINDOW:] if quality else ""
                for symbol in tail:
                    tail_quality_sum += ord(symbol)
                    tail_quality_bases += 1

                if reads_from_file >= sample_reads:
                    break

    if not length_counts or length_min is None or length_max is None:
        return None

    if quality_ascii_min is None or quality_ascii_max is None:
        quality_ascii_min = 0
        quality_ascii_max = 0

    if quality_encoding == "auto":
        quality_encoding = _guess_quality_encoding(quality_ascii_min, quality_ascii_max)
    quality_offset = 33 if quality_encoding == "phred33" else 64 if quality_encoding == "phred64" else 0
    mean_quality = (quality_sum / quality_bases) - quality_offset if quality_bases else 0.0
    tail_mean_quality = (
        (tail_quality_sum / tail_quality_bases) - quality_offset if tail_quality_bases else 0.0
    )
    cycle_mean_quality = [
        (quality_sum / count) - quality_offset
        for quality_sum, count in zip(cycle_quality_sums, cycle_quality_counts, strict=True)
        if count
    ]
    cycle_quality_p25 = [
        _percentile(values, 0.25) - quality_offset for values in cycle_quality_values if values
    ]
    quality_qscore_values = sorted(max(value - quality_offset, 0) for value in observed_quality_values)

    return ReadSummary(
        file_count=len(file_paths),
        sampled_reads=sampled_reads_total,
        length_min=length_min,
        length_max=length_max,
        length_mode=length_counts.most_common(1)[0][0],
        quality_ascii_min=quality_ascii_min,
        quality_ascii_max=quality_ascii_max,
        quality_encoding=quality_encoding,
        quality_value_count=len(observed_quality_values),
        quality_qscore_values=quality_qscore_values,
        mean_quality=mean_quality,
        tail_mean_quality=tail_mean_quality,
        cycle_mean_quality=cycle_mean_quality,
        cycle_quality_p25=cycle_quality_p25,
    )


def infer_profile(
    input_path: str | Path,
    *,
    primers_already_trimmed: bool = False,
    sample_reads: int = DEFAULT_FASTQ_SAMPLE_READS,
    quality_encoding: str = "auto",
) -> DatasetProfile:
    if quality_encoding not in {"auto", "phred33", "phred64"}:
        raise ValueError("Unsupported quality encoding.")
    if sample_reads <= 0:
        raise ValueError("sample_reads must be greater than zero.")
    fastq_files = find_fastq_files(input_path)
    if not fastq_files:
        raise ValueError("No FASTQ files found in the input directory.")

    parsed_pairs = [(path, _sample_name_and_direction(path)) for path in fastq_files]
    forward_files = [path for path, parsed in parsed_pairs if parsed and parsed[1] == "1"]
    reverse_files = [path for path, parsed in parsed_pairs if parsed and parsed[1] == "2"]
    paired = bool(forward_files and reverse_files)
    sample_names = sorted({parsed[0] for _, parsed in parsed_pairs if parsed is not None})
    # Include lane/chunk suffixes: equal file counts alone do not establish pairing.
    pair_keys = {"1": Counter(), "2": Counter()}
    for path, parsed in parsed_pairs:
        if parsed is not None:
            match = PAIR_PATTERN.search(path.name)
            assert match is not None
            key = path.name[:match.start(2)] + "?" + path.name[match.end(2):]
            pair_keys[parsed[1]][key] += 1
    pairing_complete = (
        paired
        and pair_keys["1"] == pair_keys["2"]
        and all(parsed is not None for _, parsed in parsed_pairs)
    )

    warnings: list[DatasetWarning] = []
    if paired and pair_keys["1"] != pair_keys["2"]:
        warnings.append(DatasetWarning(
            code="mismatched_pairs",
            message="Forward and reverse filenames do not identify matching sample/lane/chunk pairs.",
            severity="error",
        ))
    if any(parsed is None for _, parsed in parsed_pairs):
        warnings.append(DatasetWarning(
            code="unrecognized_fastq_names",
            message="Some FASTQ filenames have no recognized R1/R2 direction and were not profiled.",
            severity="error",
        ))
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

    forward_summary = _sample_read_summary(forward_files, sample_reads=sample_reads, quality_encoding=quality_encoding)
    reverse_summary = _sample_read_summary(reverse_files, sample_reads=sample_reads, quality_encoding=quality_encoding)
    summaries = [item for item in [forward_summary, reverse_summary] if item is not None]

    if summaries:
        read_length_min = min(item.length_min for item in summaries)
        read_length_max = max(item.length_max for item in summaries)
        quality_encodings = {item.quality_encoding for item in summaries}
        quality_encoding = quality_encodings.pop() if len(quality_encodings) == 1 else "mixed"
        quality_binned = _is_binned_quality(summaries)
        quality_profile_type = _detect_quality_profile_type(
            fastq_files,
            quality_encoding=quality_encoding,
            quality_binned=quality_binned,
        )
    else:
        read_length_min = 0
        read_length_max = 0
        quality_encoding = None
        quality_binned = False
        quality_profile_type = "unknown"

    profile = DatasetProfile(
        sample_count=(
            len(sample_names)
            if sample_names
            else max(len(forward_files), len(reverse_files), len(fastq_files))
        ),
        forward_read_count=len(forward_files),
        reverse_read_count=len(reverse_files),
        paired=paired,
        read_length_min=read_length_min,
        read_length_max=read_length_max,
        sample_names=sample_names,
        pairing_complete=pairing_complete,
        quality_encoding=quality_encoding,
        quality_profile_type=quality_profile_type,
        forward_summary=forward_summary,
        reverse_summary=reverse_summary,
        quality_binned=quality_binned,
        primers_already_trimmed=primers_already_trimmed,
        warnings=warnings,
    )
    return profile
