"""Core data models for QC and trim recommendation."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any


def selection_summary(recommendations) -> dict[str, Any]:
    """Select only eligible candidates; retain the full candidate list for diagnosis."""
    eligible = [item for item in recommendations if item.eligibility == "eligible"]
    winner = max(eligible, key=lambda item: item.score) if eligible else None
    status = ("selected" if winner else "unverified"
              if any(item.eligibility == "unverified" for item in recommendations)
              else "no_admissible_candidate")
    return {"status": status, "selected_mode": winner.mode if winner else None,
            "eligible_count": len(eligible), "candidate_count": len(recommendations)}


@dataclass(slots=True)
class DatasetWarning:
    code: str
    message: str
    severity: str = "warning"


@dataclass(slots=True)
class AssayContext:
    marker_type: str = "16S"
    forward_primer: str | None = None
    reverse_primer: str | None = None
    amplicon_length: int | None = None
    ampwrap_repository_url: str | None = None
    almaviva_repository_url: str | None = None
    amplicon_length_max: int | None = None
    provided_length_basis: str = "input"
    primer_bases_removed: int = 0

    def __post_init__(self) -> None:
        for value in (self.amplicon_length, self.amplicon_length_max):
            if value is not None and (not isinstance(value, int) or value <= 0):
                raise ValueError("Amplicon lengths must be positive integers.")
        if self.amplicon_length_max is not None and (
            self.amplicon_length is None or self.amplicon_length_max < self.amplicon_length
        ):
            raise ValueError("Maximum amplicon length requires a nominal length and must be >= it.")

    @property
    def overlap_length(self) -> int | None:
        """Conservative length in the same coordinates as the supplied FASTQs."""
        return self.amplicon_length_max or self.amplicon_length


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
    quality_qscore_values: list[int] = field(default_factory=list)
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
    quality_profile_type: str = "unknown"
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
    estimated_overlap: int | None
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
    eligibility: str = "unverified"
    exclusion_reasons: list[str] = field(default_factory=list)
    score_components: dict[str, float] = field(default_factory=dict)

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
    comparison: dict[str, Any] = field(default_factory=dict)
    retention_diagnostics: dict[str, Any] = field(default_factory=dict)
    eligibility: str = "unverified"
    exclusion_reasons: list[str] = field(default_factory=list)
    score_components: dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)
