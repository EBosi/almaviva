"""Core data models for QC and trim recommendation."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any


@dataclass(slots=True)
class DatasetWarning:
    code: str
    message: str
    severity: str = "warning"


@dataclass(slots=True)
class DatasetProfile:
    sample_count: int
    forward_read_count: int
    reverse_read_count: int
    paired: bool
    read_length_min: int
    read_length_max: int
    quality_binned: bool = False
    primers_already_trimmed: bool = False
    warnings: list[DatasetWarning] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return {
            **asdict(self),
            "warnings": [asdict(item) for item in self.warnings],
        }


@dataclass(slots=True)
class Recommendation:
    mode: str
    forward_trim: int
    reverse_trim: int
    forward_max_expected_error: float
    reverse_max_expected_error: float
    estimated_retention: float
    estimated_overlap: int
    score: float
    rationale: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)

