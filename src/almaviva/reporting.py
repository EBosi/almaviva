"""Output formatting for CLI and machine-readable reports."""

from __future__ import annotations

import json

from .models import DatasetProfile, Recommendation


def render_diagnose_text(profile: DatasetProfile) -> str:
    lines = [
        "Dataset profile",
        f"  samples: {profile.sample_count}",
        f"  paired: {'yes' if profile.paired else 'no'}",
        f"  forward files: {profile.forward_read_count}",
        f"  reverse files: {profile.reverse_read_count}",
        f"  primers already trimmed: {'yes' if profile.primers_already_trimmed else 'no'}",
    ]
    if profile.warnings:
        lines.append("Warnings")
        for warning in profile.warnings:
            lines.append(f"  [{warning.severity}] {warning.code}: {warning.message}")
    return "\n".join(lines)


def render_recommend_text(profile: DatasetProfile, recommendations: list[Recommendation]) -> str:
    lines = [render_diagnose_text(profile), "", "Recommendations"]
    for recommendation in recommendations:
        lines.extend(
            [
                f"  {recommendation.mode}",
                f"    trim: F={recommendation.forward_trim} R={recommendation.reverse_trim}",
                (
                    "    maxEE: "
                    f"F={recommendation.forward_max_expected_error} "
                    f"R={recommendation.reverse_max_expected_error}"
                ),
                f"    retention: {recommendation.estimated_retention:.1%}",
                f"    overlap: {recommendation.estimated_overlap}",
                f"    score: {recommendation.score:.2f}",
                f"    why: {recommendation.rationale}",
            ]
        )
    return "\n".join(lines)


def render_json(profile: DatasetProfile, recommendations: list[Recommendation] | None = None) -> str:
    payload = {"profile": profile.to_dict()}
    if recommendations is not None:
        payload["recommendations"] = [item.to_dict() for item in recommendations]
    return json.dumps(payload, indent=2)

