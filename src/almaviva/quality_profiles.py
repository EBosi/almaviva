"""Helpers for reasoning about sequencing quality-profile families."""

from __future__ import annotations

ILLUMINA_BINNED_QSCORES: tuple[int, ...] = (2, 12, 23, 37)


def bin_phred33_qscore(qscore: int) -> int:
    """Map a Phred33 score onto a coarse Illumina-style binned scale."""

    if qscore <= 9:
        return 2
    if qscore <= 19:
        return 12
    if qscore <= 29:
        return 23
    return 37


def bin_phred33_quality_string(quality: str) -> str:
    """Return a synthetic binned Phred33 quality string."""

    return "".join(chr(bin_phred33_qscore(ord(symbol) - 33) + 33) for symbol in quality)


def is_plausibly_illumina_binned_qscores(qscores: list[int], *, tolerance: int = 2) -> bool:
    """Heuristic check for a realistic Illumina-style binned score set."""

    if len(qscores) < 2 or len(qscores) > 8:
        return False
    if max(qscores) - min(qscores) < 10:
        return False

    for qscore in qscores:
        if min(abs(qscore - canonical) for canonical in ILLUMINA_BINNED_QSCORES) > tolerance:
            return False
    return True
