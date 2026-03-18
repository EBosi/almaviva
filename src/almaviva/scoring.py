"""Scoring and recommendation logic."""

from __future__ import annotations

from .models import DatasetProfile, Recommendation


def score_candidate(
    *,
    estimated_retention: float,
    forward_max_expected_error: float,
    reverse_max_expected_error: float,
    estimated_overlap: int,
    minimum_overlap: int,
) -> float:
    overlap_bonus = max(estimated_overlap - minimum_overlap, 0) * 0.25
    error_penalty = (forward_max_expected_error - 1.0) ** 2 + (
        reverse_max_expected_error - 1.0
    ) ** 2
    return (estimated_retention * 100.0) + overlap_bonus - error_penalty


def make_stub_recommendations(
    profile: DatasetProfile,
    *,
    minimum_overlap: int,
) -> list[Recommendation]:
    # These starter recommendations are deterministic placeholders. They let us
    # wire the CLI, tests, and report contract before real modeling work begins.
    balanced = Recommendation(
        mode="balanced",
        forward_trim=240 if profile.paired else 250,
        reverse_trim=190 if profile.paired else 0,
        forward_max_expected_error=2.0,
        reverse_max_expected_error=2.0 if profile.paired else 0.0,
        estimated_retention=0.88,
        estimated_overlap=minimum_overlap + 8 if profile.paired else 0,
        score=0.0,
        rationale="Prioritizes stable retention and comfortable overlap margins.",
    )
    strict = Recommendation(
        mode="strict_quality",
        forward_trim=max(balanced.forward_trim - 10, 0),
        reverse_trim=max(balanced.reverse_trim - 10, 0),
        forward_max_expected_error=1.0,
        reverse_max_expected_error=1.0 if profile.paired else 0.0,
        estimated_retention=0.81,
        estimated_overlap=minimum_overlap + 18 if profile.paired else 0,
        score=0.0,
        rationale="Trades some retention for tighter expected-error thresholds.",
    )
    high_retention = Recommendation(
        mode="high_retention",
        forward_trim=balanced.forward_trim + 10,
        reverse_trim=balanced.reverse_trim + 10 if profile.paired else 0,
        forward_max_expected_error=3.0,
        reverse_max_expected_error=3.0 if profile.paired else 0.0,
        estimated_retention=0.93,
        estimated_overlap=minimum_overlap if profile.paired else 0,
        score=0.0,
        rationale="Keeps more reads while staying at the minimum safe overlap.",
    )
    recommendations = [balanced, strict, high_retention]
    for recommendation in recommendations:
        recommendation.score = score_candidate(
            estimated_retention=recommendation.estimated_retention,
            forward_max_expected_error=recommendation.forward_max_expected_error,
            reverse_max_expected_error=recommendation.reverse_max_expected_error,
            estimated_overlap=recommendation.estimated_overlap,
            minimum_overlap=minimum_overlap,
        )
    recommendations.sort(key=lambda item: item.score, reverse=True)
    return recommendations

