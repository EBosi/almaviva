"""Output formatting for CLI and machine-readable reports."""

from __future__ import annotations

import json

from .models import DatasetProfile, EvaluationResult, ReadSummary, Recommendation, selection_summary


def _render_read_summary(label: str, summary: ReadSummary | None) -> list[str]:
    if summary is None:
        return [f"  {label}: unavailable"]
    return [
        f"  {label}: files={summary.file_count} sampled_reads={summary.sampled_reads}",
        (
            "    lengths: "
            f"min={summary.length_min} mode={summary.length_mode} max={summary.length_max}"
        ),
        (
            "    quality: "
            f"encoding={summary.quality_encoding} mean={summary.mean_quality:.1f} "
            f"tail_mean={summary.tail_mean_quality:.1f} "
            f"ascii={summary.quality_ascii_min}-{summary.quality_ascii_max}"
        ),
    ]


def render_diagnose_text(profile: DatasetProfile) -> str:
    lines = [
        "Dataset profile",
        f"  samples: {profile.sample_count}",
        f"  sample names: {', '.join(profile.sample_names) if profile.sample_names else 'unavailable'}",
        f"  paired: {'yes' if profile.paired else 'no'}",
        f"  pairing complete: {'yes' if profile.pairing_complete else 'no'}",
        f"  forward files: {profile.forward_read_count}",
        f"  reverse files: {profile.reverse_read_count}",
        f"  read length range: {profile.read_length_min}-{profile.read_length_max}",
        f"  quality encoding: {profile.quality_encoding or 'unknown'}",
        f"  quality profile: {profile.quality_profile_type}",
        f"  primers already trimmed: {'yes' if profile.primers_already_trimmed else 'no'}",
    ]
    if profile.assay is not None:
        lines.append("Assay context")
        lines.append(f"  marker: {profile.assay.marker_type}")
        lines.append(f"  length used for overlap (input coordinates): {profile.assay.overlap_length}")
        lines.append(f"  primer bases subtracted from supplied length: {profile.assay.primer_bases_removed}")
        lines.append(f"  forward primer: {profile.assay.forward_primer or 'unknown'}")
        lines.append(f"  reverse primer: {profile.assay.reverse_primer or 'unknown'}")
        lines.append(
            f"  amplicon length: {profile.assay.amplicon_length if profile.assay.amplicon_length is not None else 'unknown'}"
        )
    lines.extend(_render_read_summary("forward", profile.forward_summary))
    if profile.reverse_read_count:
        lines.extend(_render_read_summary("reverse", profile.reverse_summary))
    if profile.warnings:
        lines.append("Warnings")
        for warning in profile.warnings:
            lines.append(f"  [{warning.severity}] {warning.code}: {warning.message}")
    return "\n".join(lines)


def render_evaluation_text(evaluation: EvaluationResult) -> str:
    lines = [
        "Parameter evaluation",
        f"  trim: F={evaluation.forward_trim} R={evaluation.reverse_trim}",
        (
            "  maxEE: "
            f"F={evaluation.forward_max_expected_error} "
            f"R={evaluation.reverse_max_expected_error}"
        ),
        (f"  sampled paired filter retention: {evaluation.estimated_retention:.1%}"
         if evaluation.retention_diagnostics.get("model") == "empirical_paired_v1"
         else f"  length retention: {evaluation.estimated_retention:.1%}"),
        f"  estimated post-filter retention: {evaluation.effective_retention:.1%}",
        f"  overlap: {evaluation.estimated_overlap if evaluation.estimated_overlap is not None else 'unknown'}",
        f"  merge risk: {evaluation.merge_risk}",
        f"  error pressure: {evaluation.expected_error_pressure:.2f}",
        (
            "  score breakdown: "
            f"retention={evaluation.retention_score_component:.2f} "
            f"overlap_bonus={evaluation.overlap_score_bonus:.2f} "
            f"ee_penalty={evaluation.expected_error_penalty:.2f}"
        ),
        f"  score: {evaluation.score:.2f}",
        f"  verdict: {evaluation.quality_verdict}",
        f"  eligibility: {evaluation.eligibility}",
        f"  exclusion reasons: {', '.join(evaluation.exclusion_reasons) or 'none'}",
        f"  complete score components: {evaluation.score_components}",
    ]
    if evaluation.warnings:
        lines.append("  warnings:")
        for warning in evaluation.warnings:
            lines.append(f"    - {warning}")
    if evaluation.comparison:
        lines.append("  comparison to built-in recommendations:")
        lines.append(
            "    "
            f"rank_if_included={evaluation.comparison.get('rank_if_included', 'unknown')}/"
            f"{evaluation.comparison.get('recommendation_count', 'unknown') + 1 if evaluation.comparison.get('recommendation_count') is not None else 'unknown'}"
        )
        if evaluation.comparison.get("best_mode") is not None:
            lines.append(
                "    "
                f"best_mode={evaluation.comparison['best_mode']} "
                f"score_delta_vs_best={evaluation.comparison.get('score_delta_vs_best', 'unknown')}"
            )
        if evaluation.comparison.get("closest_mode") is not None:
            trim_delta = evaluation.comparison.get("trim_delta_vs_closest", {})
            ee_delta = evaluation.comparison.get("max_ee_delta_vs_closest", {})
            lines.append(
                "    "
                f"closest_mode={evaluation.comparison['closest_mode']} "
                f"score_delta_vs_closest={evaluation.comparison.get('score_delta_vs_closest', 'unknown')}"
            )
            lines.append(
                "    "
                f"delta_vs_closest trim=F{trim_delta.get('forward', 'unknown')}/R{trim_delta.get('reverse', 'unknown')} "
                f"maxEE=F{ee_delta.get('forward', 'unknown')}/R{ee_delta.get('reverse', 'unknown')}"
            )
        outranked_by = evaluation.comparison.get("outranked_by")
        if outranked_by:
            lines.append(f"    outranked_by={', '.join(outranked_by)}")
        outperforms = evaluation.comparison.get("outperforms")
        if outperforms:
            lines.append(f"    outperforms={', '.join(outperforms)}")
    return "\n".join(lines)


def render_recommend_text(
    profile: DatasetProfile,
    recommendations: list[Recommendation],
    evaluation: EvaluationResult | None = None,
) -> str:
    lines = [render_diagnose_text(profile), "", "Recommendations"]
    if evaluation is not None:
        lines = [render_diagnose_text(profile), "", render_evaluation_text(evaluation), "", "Recommendations"]
    selection = selection_summary(recommendations)
    lines.append(f"  selection status: {selection['status']}")
    lines.append(f"  selected mode: {selection['selected_mode'] or 'none'}")
    for recommendation in recommendations:
        robust = recommendation.diagnostics.get("robustness")
        lines.extend(
            [
                f"  {recommendation.mode}",
                f"    eligibility: {recommendation.eligibility}",
                f"    exclusion reasons: {', '.join(recommendation.exclusion_reasons) or 'none'}",
                f"    complete score components: {recommendation.score_components}",
                f"    trim: F={recommendation.forward_trim} R={recommendation.reverse_trim}",
                (
                    "    maxEE: "
                    f"F={recommendation.forward_max_expected_error} "
                    f"R={recommendation.reverse_max_expected_error}"
                ),
                (f"    mean sample filter retention: {recommendation.estimated_retention:.1%}"
                 if robust else f"    sampled paired filter retention: {recommendation.estimated_retention:.1%}"
                 if recommendation.diagnostics.get("retention", {}).get("model") == "empirical_paired_v1"
                 else f"    length retention: {recommendation.estimated_retention:.1%}"),
                f"    estimated post-filter retention: {recommendation.effective_retention:.1%}",
                f"    overlap: {recommendation.estimated_overlap if recommendation.estimated_overlap is not None else 'unknown'}",
                (
                    "    overlap margin: "
                    f"{recommendation.overlap_margin if recommendation.overlap_margin is not None else 'unknown'}"
                ),
                f"    merge risk: {recommendation.merge_risk or 'unknown'}",
                (
                    "    conservative EE proxy: "
                    f"F={recommendation.forward_expected_error_proxy if recommendation.forward_expected_error_proxy is not None else 'unknown'} "
                    f"R={recommendation.reverse_expected_error_proxy if recommendation.reverse_expected_error_proxy is not None else 'unknown'}"
                ),
                (
                    "    score breakdown: "
                    f"retention={recommendation.retention_score_component if recommendation.retention_score_component is not None else 'unknown'} "
                    f"overlap_bonus={recommendation.overlap_score_bonus if recommendation.overlap_score_bonus is not None else 'unknown'} "
                    f"ee_penalty={recommendation.expected_error_penalty if recommendation.expected_error_penalty is not None else 'unknown'}"
                ),
                f"    score: {recommendation.score:.2f}",
                f"    why: {recommendation.rationale}",
            ]
        )
        if robust:
            lines.append(f"    worst sample retention: {robust['worst_sample_retention']:.1%}")
            lines.append(f"    mean retained-base expected error: {robust['mean_sample_error_per_base']:.6g}")
        if recommendation.diagnostics:
            lines.append(
                "    rationale detail: "
                f"forward_tail_drop={recommendation.diagnostics.get('forward_tail_drop', 'unknown')} "
                f"reverse_tail_drop={recommendation.diagnostics.get('reverse_tail_drop', 'unknown')} "
                f"conservative_curve={recommendation.diagnostics.get('curve_mode', 'unknown')} "
                f"quality_cutoffs=F:{recommendation.diagnostics.get('forward_quality_cutoff', 'unknown')} "
                f"R:{recommendation.diagnostics.get('reverse_quality_cutoff', 'unknown')}"
            )
    return "\n".join(lines)


def render_json(
    profile: DatasetProfile,
    recommendations: list[Recommendation] | None = None,
    evaluation: EvaluationResult | None = None,
    *,
    search_summary: dict | None = None,
) -> str:
    payload = {"profile": profile.to_dict()}
    if recommendations is not None:
        payload["recommendations"] = [item.to_dict() for item in recommendations]
        payload["selection"] = selection_summary(recommendations)
    if evaluation is not None:
        payload["evaluation"] = evaluation.to_dict()
    if search_summary is not None:
        payload["search"] = search_summary
    return json.dumps(payload, indent=2)
