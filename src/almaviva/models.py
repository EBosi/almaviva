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
class AssayContext:
    forward_primer: str | None = None
    reverse_primer: str | None = None
    amplicon_length: int | None = None


@dataclass(slots=True)
class ReadSummary:
    file_count: int
    sampled_reads: int
    length_min: int
    length_max: int
    length_mode: int
    quality_ascii_min: int
    quality_ascii_max: int
    quality_encoding: str
    quality_value_count: int
    mean_quality: float
    tail_mean_quality: float
    cycle_mean_quality: list[float] = field(default_factory=list)
    cycle_quality_p25: list[float] = field(default_factory=list)


@dataclass(slots=True)
class DatasetProfile:
    sample_count: int
    forward_read_count: int
    reverse_read_count: int
    paired: bool
    read_length_min: int
    read_length_max: int
    sample_names: list[str] = field(default_factory=list)
    pairing_complete: bool = False
    quality_encoding: str | None = None
    forward_summary: ReadSummary | None = None
    reverse_summary: ReadSummary | None = None
    assay: AssayContext | None = None
    quality_binned: bool = False
    primers_already_trimmed: bool = False
    warnings: list[DatasetWarning] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["warnings"] = [asdict(item) for item in self.warnings]
        return payload


@dataclass(slots=True)
class Recommendation:
    mode: str
    forward_trim: int
    reverse_trim: int
    forward_max_expected_error: float
    reverse_max_expected_error: float
    estimated_retention: float
    effective_retention: float
    estimated_overlap: int
    score: float
    rationale: str
    overlap_margin: int | None = None
    merge_risk: str | None = None
    forward_expected_error_proxy: float | None = None
    reverse_expected_error_proxy: float | None = None
    retention_score_component: float | None = None
    overlap_score_bonus: float | None = None
    expected_error_penalty: float | None = None
    diagnostics: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(slots=True)
class EvaluationResult:
    forward_trim: int
    reverse_trim: int
    forward_max_expected_error: float
    reverse_max_expected_error: float
    estimated_retention: float
    effective_retention: float
    estimated_overlap: int | None
    merge_risk: str
    expected_error_pressure: float
    score: float
    retention_score_component: float
    overlap_score_bonus: float
    expected_error_penalty: float
    quality_verdict: str
    warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)
