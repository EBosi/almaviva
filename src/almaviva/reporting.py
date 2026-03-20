"""Output formatting for CLI and machine-readable reports."""

from __future__ import annotations

import json

from .models import DatasetProfile, EvaluationResult, ReadSummary, Recommendation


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
        f"  primers already trimmed: {'yes' if profile.primers_already_trimmed else 'no'}",
    ]
    if profile.assay is not None:
        lines.append("Assay context")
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
        f"  length retention: {evaluation.estimated_retention:.1%}",
        f"  effective retention: {evaluation.effective_retention:.1%}",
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
    ]
    if evaluation.warnings:
        lines.append("  warnings:")
        for warning in evaluation.warnings:
            lines.append(f"    - {warning}")
    return "\n".join(lines)


def render_recommend_text(
    profile: DatasetProfile,
    recommendations: list[Recommendation],
    evaluation: EvaluationResult | None = None,
) -> str:
    lines = [render_diagnose_text(profile), "", "Recommendations"]
    if evaluation is not None:
        lines = [render_diagnose_text(profile), "", render_evaluation_text(evaluation), "", "Recommendations"]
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
                f"    length retention: {recommendation.estimated_retention:.1%}",
                f"    effective retention: {recommendation.effective_retention:.1%}",
                f"    overlap: {recommendation.estimated_overlap}",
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
) -> str:
    payload = {"profile": profile.to_dict()}
    if recommendations is not None:
        payload["recommendations"] = [item.to_dict() for item in recommendations]
    if evaluation is not None:
        payload["evaluation"] = evaluation.to_dict()
    return json.dumps(payload, indent=2)


def render_benchmark_text(payload: dict[str, object]) -> str:
    winner = payload["winner"]
    baseline = payload["baseline"]
    timing = payload["timing_ms"]
    lines = [
        "Benchmark summary",
        f"  dataset: {payload['dataset']}",
        (
            "  timing ms: "
            f"profile={timing['profile']} recommend={timing['recommend']} total={timing['total']}"
        ),
        "Winner",
        (
            "  "
            f"{winner['mode']} trim F={winner['forward_trim']} R={winner['reverse_trim']} "
            f"maxEE F={winner['forward_max_expected_error']} R={winner['reverse_max_expected_error']}"
        ),
        (
            "  "
            f"score={winner['score']:.2f} retention={winner['estimated_retention']:.1%} "
            f"overlap={winner['estimated_overlap']}"
        ),
        "Baseline",
        (
            "  "
            f"legacy_fixed trim F={baseline['forward_trim']} R={baseline['reverse_trim']} "
            f"maxEE F={baseline['forward_max_expected_error']} R={baseline['reverse_max_expected_error']}"
        ),
        (
            "  "
            f"score={baseline['score']:.2f} retention={baseline['estimated_retention']:.1%} "
            f"overlap={baseline['estimated_overlap']}"
        ),
        "Delta vs baseline",
        (
            "  "
            f"score={payload['score_delta_vs_baseline']} "
            f"retention={payload['retention_delta_vs_baseline']} "
            f"overlap={payload['overlap_delta_vs_baseline']}"
        ),
    ]
    dada2_payload = payload.get("dada2_benchmark")
    if dada2_payload:
        lines.append("DADA2 benchmark")
        lines.append(f"  source: {dada2_payload['source']}")
        ground_truth = dada2_payload.get("ground_truth")
        if ground_truth:
            lines.append(
                "  ground truth: "
                f"source={ground_truth['source']} expected_asvs={ground_truth['expected_asvs']}"
            )
        best_observed = dada2_payload.get("best_observed_recommendation")
        if best_observed:
            observed = best_observed["observed"]
            lines.append(
                "  best observed recommendation: "
                f"{best_observed['mode']} observed_score={best_observed['observed_score']}"
            )
            lines.append(
                "  observed DADA2: "
                f"nonchim_reads={observed.get('nonchim_reads', 'unknown')} "
                f"asvs={observed.get('asvs', 'unknown')}"
            )
        best_truth = dada2_payload.get("best_truth_recommendation")
        if best_truth and best_truth.get("truth_metrics"):
            metrics = best_truth["truth_metrics"]
            lines.append(
                "  best truth recommendation: "
                f"{best_truth['mode']} "
                f"F1={metrics['f1']} precision={metrics['precision']} recall={metrics['recall']}"
            )
            lines.append(
                "  truth metrics: "
                f"TP={metrics['tp']} FP={metrics['fp']} FN={metrics['fn']}"
            )
        baseline = dada2_payload.get("baseline")
        if baseline:
            observed = baseline["observed"]
            lines.append(
                "  baseline observed: "
                f"observed_score={baseline['observed_score']} "
                f"nonchim_reads={observed.get('nonchim_reads', 'unknown')} "
                f"asvs={observed.get('asvs', 'unknown')}"
            )
            if baseline.get("truth_metrics"):
                metrics = baseline["truth_metrics"]
                lines.append(
                    "  baseline truth: "
                    f"F1={metrics['f1']} precision={metrics['precision']} recall={metrics['recall']} "
                    f"TP={metrics['tp']} FP={metrics['fp']} FN={metrics['fn']}"
                )
        observed_by_tool = dada2_payload.get("best_observed_by_tool", [])
        if observed_by_tool:
            lines.append("  best observed by tool")
            for item in observed_by_tool:
                lines.append(
                    "    "
                    f"{item['source_tool']}: observed_score={item['observed_score']} "
                    f"trim=F{item['forward_trim']}/R{item['reverse_trim']} "
                    f"maxEE=F{item['forward_max_ee']}/R{item['reverse_max_ee']} "
                    f"nonchim_reads={item['nonchim_reads']} asvs={item['asvs']}"
                )
    return "\n".join(lines)
