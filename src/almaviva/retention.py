"""Empirical paired filter retention for a deliberately explicit filter contract.

Already primer-trimmed input; truncLen > 0, trimLeft=0, truncQ=2, maxN=0,
minLen=20, no PhiX/complexity filtering. Does not predict denoising or merging.
"""
from __future__ import annotations

from array import array
from dataclasses import dataclass
from itertools import zip_longest
import math
from pathlib import Path
import random

from .qc import PAIR_PATTERN, _open_fastq, find_fastq_files


@dataclass(frozen=True)
class ReadFilterProfile:
    cumulative_ee: array
    usable_length: int

    @classmethod
    def build(cls, sequence: str, quality: str, offset: int):
        values = array("d", [0.0])
        usable = len(sequence)
        for i, (base, symbol) in enumerate(zip(sequence, quality, strict=True)):
            q = ord(symbol) - offset
            if q < 0 or q > 93:
                raise ValueError("Quality incompatible with the explicit encoding.")
            if q <= 2 or base.upper() not in "ACGT":
                usable = min(usable, i)
            values.append(values[-1] + 10 ** (-q / 10))
        return cls(values, usable)

    def passes(self, trim: int, max_ee: float) -> bool:
        return 20 <= trim <= self.usable_length and self.cumulative_ee[trim] <= max_ee


def _records(path):
    with _open_fastq(path) as handle:
        while header := handle.readline():
            sequence = handle.readline().rstrip("\r\n")
            plus = handle.readline()
            quality = handle.readline().rstrip("\r\n")
            if (not header.startswith("@") or not plus.startswith("+") or not sequence
                    or len(sequence) != len(quality)
                    or any(not 33 <= ord(q) <= 126 for q in quality)):
                raise ValueError(f"Malformed FASTQ record in {path}")
            identifier = header[1:].split()[0]
            if identifier.endswith(("/1", "/2")):
                identifier = identifier[:-2]
            yield identifier, sequence, quality


class PairedRetentionEstimator:
    def __init__(self, samples, *, sampling, seed, encoding, scanned_pairs):
        self.samples = samples
        self.sampling = sampling
        self.seed = seed
        self.encoding = encoding
        self.scanned_pairs = scanned_pairs
        self._cache = {}

    @classmethod
    def from_directory(cls, directory, *, sample_pairs=2000, sampling="head", seed=0,
                       encoding="phred33"):
        if sample_pairs <= 0 or sampling not in {"head", "reservoir"}:
            raise ValueError("Positive sample_pairs and head/reservoir sampling required.")
        if encoding not in {"phred33", "phred64"}:
            raise ValueError("An explicit phred33/phred64 encoding is required.")
        groups = {}
        for path in find_fastq_files(directory):
            match = PAIR_PATTERN.search(path.name)
            if match is None:
                raise ValueError(f"Cannot identify FASTQ direction: {path.name}")
            key = path.name[:match.start(2)] + "?" + path.name[match.end(2):]
            groups.setdefault(key, {})[match.group(2)] = path
        if not groups or any(set(pair) != {"1", "2"} for pair in groups.values()):
            raise ValueError("Empirical retention requires complete matching R1/R2 files.")
        samples, scanned = {}, {}
        rng = random.Random(seed)
        offset = 33 if encoding == "phred33" else 64
        for name, paths in sorted(groups.items()):
            selected = []
            count = 0
            for f, r in zip_longest(_records(paths["1"]), _records(paths["2"])):
                if f is None or r is None or f[0] != r[0]:
                    raise ValueError(f"Unmatched paired read IDs/counts in {name}, pair {count + 1}")
                count += 1
                if count <= sample_pairs:
                    selected.append((f, r))
                elif sampling == "reservoir":
                    index = rng.randrange(count)
                    if index < sample_pairs:
                        selected[index] = (f, r)
                if sampling == "head" and count == sample_pairs:
                    break
            if not selected:
                raise ValueError(f"No paired reads found in {name}")
            samples[name] = [(ReadFilterProfile.build(f[1], f[2], offset),
                              ReadFilterProfile.build(r[1], r[2], offset)) for f, r in selected]
            scanned[name] = count
        return cls(samples, sampling=sampling, seed=seed, encoding=encoding, scanned_pairs=scanned)

    def estimate(self, forward_trim, reverse_trim, forward_max_ee, reverse_max_ee):
        if any(not isinstance(t, int) or t <= 0 for t in (forward_trim, reverse_trim)):
            raise ValueError("Empirical retention requires positive integer truncation lengths.")
        if any(not math.isfinite(e) or e < 0 for e in (forward_max_ee, reverse_max_ee)):
            raise ValueError("maxEE must be finite and nonnegative.")
        key = forward_trim, reverse_trim, forward_max_ee, reverse_max_ee
        if key in self._cache:
            return self._cache[key]
        per_file = {}
        for name, pairs in self.samples.items():
            retained = 0
            ee_sum = 0.0
            for f, r in pairs:
                if f.passes(forward_trim, forward_max_ee) and r.passes(reverse_trim, reverse_max_ee):
                    retained += 1
                    ee_sum += f.cumulative_ee[forward_trim] + r.cumulative_ee[reverse_trim]
            per_file[name] = {"sampled_pairs": len(pairs), "retained_pairs": retained,
                              "fraction": retained / len(pairs), "retained_expected_errors": ee_sum,
                              "retained_bases": retained * (forward_trim + reverse_trim)}
        total = sum(row["sampled_pairs"] for row in per_file.values())
        retained = sum(row["retained_pairs"] for row in per_file.values())
        result = {
            "model": "empirical_paired_v1", "sampled_pairs": total,
            "retained_pairs": retained, "fraction": retained / total,
            "per_file_pair": per_file, "sampling": self.sampling, "seed": self.seed,
            "quality_encoding": self.encoding,
            "scanned_pairs": self.scanned_pairs,
            "scope": "filter_only; pooled sampled pairs, not depth-weighted dataset retention",
            "filter_contract": {"truncQ": 2, "maxN": 0, "minLen": 20, "trimLeft": 0,
                                "rm.phix": False, "rm.lowcomplex": False},
        }
        self._cache[key] = result
        return result
