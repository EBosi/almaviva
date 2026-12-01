"""Scoring and recommendation logic."""

from __future__ import annotations

import math

from .retention import PairedRetentionEstimator
from .models import DatasetProfile, EvaluationResult, ReadSummary, Recommendation


def score_candidate(
    *,
    estimated_retention: float,
    forward_max_expected_error: float,
    reverse_max_expected_error: float,
    estimated_overlap: int,
    minimum_overlap: int,
) -> float:
    overlap_bonus = _overlap_bonus(
        estimated_overlap=estimated_overlap,
        minimum_overlap=minimum_overlap,
    )
    error_penalty = (forward_max_expected_error - 1.0) ** 2 + (
        reverse_max_expected_error - 1.0
    ) ** 2
    return (estimated_retention * 100.0) + overlap_bonus - error_penalty


def score_breakdown(
    *,
    estimated_retention: float,
    forward_max_expected_error: float,
    reverse_max_expected_error: float,
    estimated_overlap: int,
    minimum_overlap: int,
) -> tuple[float, float, float, float]:
    retention_component = estimated_retention * 100.0
    overlap_bonus = _overlap_bonus(
        estimated_overlap=estimated_overlap,
        minimum_overlap=minimum_overlap,
    )
    error_penalty = (forward_max_expected_error - 1.0) ** 2 + (
        reverse_max_expected_error - 1.0
    ) ** 2
    score = retention_component + overlap_bonus - error_penalty
    return score, retention_component, overlap_bonus, error_penalty


def _short_amplicon_overlap_cap(
    *,
    amplicon_length: int | None,
    forward_read_length: int | None,
    reverse_read_length: int | None,
    paired: bool,
) -> int:
    if not paired:
        return 48
    if (
        amplicon_length is None
        or forward_read_length is None
        or reverse_read_length is None
        or forward_read_length <= 0
        or reverse_read_length <= 0
    ):
        return 48

    combined_read_length = forward_read_length + reverse_read_length
    relative_amplicon_length = amplicon_length / combined_read_length
    if relative_amplicon_length <= 0.45:
        return 12
    if relative_amplicon_length <= 0.60:
        return 20
    if relative_amplicon_length <= 0.75:
        return 32
    return 48


def _overlap_bonus(
    *,
    estimated_overlap: int,
    minimum_overlap: int,
    overlap_cap: int = 48,
) -> float:
    return min(max(estimated_overlap - minimum_overlap, 0), overlap_cap) * 0.25


def make_stub_recommendations(
    profile: DatasetProfile,
    *,
    minimum_overlap: int,
    retention_estimator: PairedRetentionEstimator | None = None,
) -> list[Recommendation]:
    marker_type = profile.assay.marker_type if profile.assay is not None else "16S"
    forward_read_length = _observed_read_length(profile.forward_summary) or profile.read_length_max or 250
    reverse_read_length = (
        _observed_read_length(profile.reverse_summary) or profile.read_length_max or 250
    )
    amplicon_length = profile.assay.overlap_length if profile.assay is not None else None

    balanced_forward_trim = _recommended_trim_length(
        profile.forward_summary,
        fallback=forward_read_length - 50,
        quality_profile_type=profile.quality_profile_type,
        marker_type=marker_type,
    )
    balanced_reverse_trim = (
        _recommended_trim_length(
            profile.reverse_summary,
            fallback=reverse_read_length - 80,
            quality_profile_type=profile.quality_profile_type,
            marker_type=marker_type,
        )
        if profile.paired
        else 0
    )
    if _needs_aggressive_reverse_clipping(profile, marker_type=marker_type):
        balanced_reverse_trim = max(balanced_reverse_trim - 12, 1)

    strict_forward_trim = max(balanced_forward_trim - 15, 1)
    reverse_tail_drop = _tail_drop(profile.reverse_summary)
    strict_reverse_offset = 33 if profile.paired and reverse_tail_drop >= 10 else 20
    if _needs_aggressive_reverse_clipping(profile, marker_type=marker_type):
        strict_reverse_offset = max(strict_reverse_offset, 45)
    strict_reverse_trim = (
        max(balanced_reverse_trim - strict_reverse_offset, 1) if profile.paired else 0
    )
    retention_forward_trim = min(balanced_forward_trim + 15, forward_read_length)
    retention_reverse_trim = (
        min(balanced_reverse_trim + 20, reverse_read_length) if profile.paired else 0
    )
    balanced_forward_max_ee = _recommended_max_expected_error(
        profile.forward_summary,
        trim_length=balanced_forward_trim,
        mode="balanced",
        quality_profile_type=profile.quality_profile_type,
        marker_type=marker_type,
    )
    balanced_reverse_max_ee = (
        _recommended_max_expected_error(
            profile.reverse_summary,
            trim_length=balanced_reverse_trim,
            mode="balanced",
            quality_profile_type=profile.quality_profile_type,
            marker_type=marker_type,
        )
        if profile.paired
        else 0.0
    )
    strict_forward_max_ee = _recommended_max_expected_error(
        profile.forward_summary,
        trim_length=strict_forward_trim,
        mode="strict_quality",
        quality_profile_type=profile.quality_profile_type,
        marker_type=marker_type,
    )
    strict_reverse_max_ee = (
        _recommended_max_expected_error(
            profile.reverse_summary,
            trim_length=strict_reverse_trim,
            mode="strict_quality",
            quality_profile_type=profile.quality_profile_type,
            marker_type=marker_type,
        )
        if profile.paired
        else 0.0
    )
    retention_forward_max_ee = _recommended_max_expected_error(
        profile.forward_summary,
        trim_length=retention_forward_trim,
        mode="high_retention",
        quality_profile_type=profile.quality_profile_type,
        marker_type=marker_type,
    )
    retention_reverse_max_ee = (
        _recommended_max_expected_error(
            profile.reverse_summary,
            trim_length=retention_reverse_trim,
            mode="high_retention",
            quality_profile_type=profile.quality_profile_type,
            marker_type=marker_type,
        )
        if profile.paired
        else 0.0
    )
    if _is_ultra_strict_ribosomal_profile(
        profile,
        minimum_overlap=minimum_overlap,
        amplicon_length=amplicon_length,
        forward_read_length=forward_read_length,
        reverse_read_length=reverse_read_length if profile.paired else None,
    ):
        strict_forward_max_ee = min(strict_forward_max_ee, 0.1)
        strict_reverse_max_ee = min(strict_reverse_max_ee, 0.1) if profile.paired else 0.0
        balanced_forward_max_ee = min(balanced_forward_max_ee, 0.2)
        balanced_reverse_max_ee = min(balanced_reverse_max_ee, 0.2) if profile.paired else 0.0

    candidates = [
        (
            "balanced",
            balanced_forward_trim,
            balanced_reverse_trim,
            balanced_forward_max_ee,
            balanced_reverse_max_ee,
            "Balances overlap safety against the reverse-read quality drop.",
        ),
        (
            "strict_quality",
            strict_forward_trim,
            strict_reverse_trim,
            strict_forward_max_ee,
            strict_reverse_max_ee,
            "Cuts deeper into the low-quality tail and tightens expected-error limits.",
        ),
        (
            "high_retention",
            retention_forward_trim,
            retention_reverse_trim,
            retention_forward_max_ee,
            retention_reverse_max_ee,
            "Retains more sequence while accepting higher expected-error pressure.",
        ),
    ]
    seed_candidates = list(candidates)

    if _should_add_figaro_like_candidate(profile, marker_type=marker_type):
        figaro_like_forward_trim = max(balanced_forward_trim - 28, 1)
        figaro_like_reverse_trim = max(balanced_reverse_trim - 36, 1) if profile.paired else 0
        seed_candidates.append(
            (
                "figaro_like",
                figaro_like_forward_trim,
                figaro_like_reverse_trim,
                2.0,
                2.0 if profile.paired else 0.0,
                "Adds a conservative FIGARO-like fallback for fragile reverse-read profiles.",
            )
        )
        figaro_core_forward_trim = max(strict_forward_trim - 28, 1)
        if profile.paired:
            figaro_core_reverse_trim = strict_reverse_trim if strict_reverse_trim >= 130 else min(strict_reverse_trim + 9, balanced_reverse_trim)
        else:
            figaro_core_reverse_trim = 0
        seed_candidates.append(
            (
                "figaro_core",
                figaro_core_forward_trim,
                figaro_core_reverse_trim,
                2.0,
                2.0 if profile.paired else 0.0,
                "Adds a FIGARO-faithful fallback with a markedly shorter forward trim for fragile paired-end profiles.",
            )
        )
    if _should_add_figaro_standard_candidate(profile, marker_type=marker_type):
        figaro_standard_forward_trim = max(strict_forward_trim - 7, 1)
        figaro_standard_reverse_trim = max(strict_reverse_trim - 11, 1) if profile.paired else 0
        seed_candidates.append(
            (
                "figaro_standard",
                figaro_standard_forward_trim,
                figaro_standard_reverse_trim,
                2.0,
                2.0 if profile.paired else 0.0,
                "Adds a shorter FIGARO-derived paired-end fallback for standard profiles with moderate reverse decay.",
            )
        )
        figaro_refined_forward_trim, figaro_refined_reverse_trim, figaro_refined_forward_max_ee, figaro_refined_reverse_max_ee = _refine_local_candidate(
            profile,
            retention_estimator=retention_estimator,
            marker_type=marker_type,
            minimum_overlap=minimum_overlap,
            amplicon_length=amplicon_length,
            forward_read_length=forward_read_length,
            reverse_read_length=reverse_read_length if profile.paired else None,
            forward_trim=figaro_standard_forward_trim,
            reverse_trim=figaro_standard_reverse_trim,
            forward_max_expected_error=1.8,
            reverse_max_expected_error=1.6 if profile.paired else 0.0,
        )
        candidates.append(
            (
                "figaro_refined",
                figaro_refined_forward_trim,
                figaro_refined_reverse_trim,
                figaro_refined_forward_max_ee,
                figaro_refined_reverse_max_ee,
                "Refines a FIGARO-like trim point with slightly tighter expected-error control to reduce residual spurious ASVs without changing the trim regime.",
            )
        )
    if (
        profile.paired
        and marker_type in {"16S", "18S"}
        and profile.quality_profile_type == "illumina_standard"
        and amplicon_length is not None
        and retention_forward_trim + retention_reverse_trim >= amplicon_length + minimum_overlap
        and balanced_forward_trim + balanced_reverse_trim < amplicon_length + minimum_overlap + 12
    ):
        required_total_trim = amplicon_length + minimum_overlap
        overlap_target = min(
            retention_forward_trim + retention_reverse_trim,
            required_total_trim + (
                2
                if balanced_forward_trim + balanced_reverse_trim < required_total_trim
                else 4
            ),
        )
        forward_tail_quality = (
            profile.forward_summary.tail_mean_quality if profile.forward_summary is not None else 0.0
        )
        reverse_tail_quality = (
            profile.reverse_summary.tail_mean_quality if profile.reverse_summary is not None else 0.0
        )
        overlap_rescue_reverse_trim = min(
            max(
                int(
                    round(
                        overlap_target
                        * (0.55 if reverse_tail_quality < forward_tail_quality - 3 else 0.5)
                    )
                ),
                1,
            ),
            reverse_read_length,
        )
        overlap_rescue_forward_trim = min(
            max(overlap_target - overlap_rescue_reverse_trim, 1),
            forward_read_length,
        )
        if overlap_rescue_forward_trim + overlap_rescue_reverse_trim < required_total_trim:
            overlap_rescue_forward_trim = min(
                max(required_total_trim - overlap_rescue_reverse_trim, 1),
                forward_read_length,
            )
        if overlap_rescue_forward_trim + overlap_rescue_reverse_trim < required_total_trim:
            overlap_rescue_reverse_trim = min(
                max(required_total_trim - overlap_rescue_forward_trim, 1),
                reverse_read_length,
            )
        seed_candidates.append(
            (
                "figaro_overlap",
                overlap_rescue_forward_trim,
                overlap_rescue_reverse_trim,
                2.0,
                3.0,
                "Adds an overlap-rescue fallback when quality-driven clipping would otherwise make merging unsafe.",
            )
        )
        (
            overlap_refined_forward_trim,
            overlap_refined_reverse_trim,
            overlap_refined_forward_max_ee,
            overlap_refined_reverse_max_ee,
        ) = _refine_local_candidate(
            profile,
            retention_estimator=retention_estimator,
            marker_type=marker_type,
            minimum_overlap=minimum_overlap,
            amplicon_length=amplicon_length,
            forward_read_length=forward_read_length,
            reverse_read_length=reverse_read_length if profile.paired else None,
            forward_trim=overlap_rescue_forward_trim,
            reverse_trim=overlap_rescue_reverse_trim,
            forward_max_expected_error=2.0,
            reverse_max_expected_error=3.0 if profile.paired else 0.0,
        )
        candidates.append(
            (
                "figaro_overlap_refined",
                overlap_refined_forward_trim,
                overlap_refined_reverse_trim,
                overlap_refined_forward_max_ee,
                overlap_refined_reverse_max_ee,
                "Refines the overlap-rescue seed to keep merging safe while trimming away unnecessary low-quality tails.",
            )
        )
        bridge_forward_trim = max(balanced_forward_trim - 20, 1)
        bridge_reverse_trim = min(
            max(required_total_trim - bridge_forward_trim + 2, balanced_reverse_trim + 15),
            reverse_read_length,
        )
        seed_candidates.append(
            (
                "figaro_bridge",
                bridge_forward_trim,
                bridge_reverse_trim,
                2.0,
                3.0,
                "Adds a bridge seed that shortens the forward read while reinflating the reverse read to cover overlap-sensitive standard profiles.",
            )
        )
        (
            bridge_refined_forward_trim,
            bridge_refined_reverse_trim,
            bridge_refined_forward_max_ee,
            bridge_refined_reverse_max_ee,
        ) = _refine_local_candidate(
            profile,
            retention_estimator=retention_estimator,
            marker_type=marker_type,
            minimum_overlap=minimum_overlap,
            amplicon_length=amplicon_length,
            forward_read_length=forward_read_length,
            reverse_read_length=reverse_read_length if profile.paired else None,
            forward_trim=bridge_forward_trim,
            reverse_trim=bridge_reverse_trim,
            forward_max_expected_error=2.0,
            reverse_max_expected_error=3.0 if profile.paired else 0.0,
        )
        candidates.append(
            (
                "figaro_bridge_refined",
                bridge_refined_forward_trim,
                bridge_refined_reverse_trim,
                bridge_refined_forward_max_ee,
                bridge_refined_reverse_max_ee,
                "Refines the bridge seed with a local trim/EE search to capture FIGARO-like forward-short/reverse-long tradeoffs.",
            )
        )

    # Meta-search layer: refine all seed families locally, then rerank the union.
    search_modes = {"figaro_like", "figaro_core", "figaro_standard", "figaro_overlap", "figaro_bridge"}
    seen_seed_modes: set[str] = set()
    for mode, forward_trim, reverse_trim, forward_max_ee, reverse_max_ee, rationale in seed_candidates:
        if mode in seen_seed_modes:
            continue
        seen_seed_modes.add(mode)
        candidates.append((mode, forward_trim, reverse_trim, forward_max_ee, reverse_max_ee, rationale))
        if mode not in search_modes:
            continue
        (
            search_forward_trim,
            search_reverse_trim,
            search_forward_max_ee,
            search_reverse_max_ee,
        ) = _refine_local_candidate(
            profile,
            retention_estimator=retention_estimator,
            marker_type=marker_type,
            minimum_overlap=minimum_overlap,
            amplicon_length=amplicon_length,
            forward_read_length=forward_read_length,
            reverse_read_length=reverse_read_length if profile.paired else None,
            forward_trim=forward_trim,
            reverse_trim=reverse_trim,
            forward_max_expected_error=forward_max_ee,
            reverse_max_expected_error=reverse_max_ee if profile.paired else 0.0,
        )
        if (
            search_forward_trim,
            search_reverse_trim,
            float(search_forward_max_ee),
            float(search_reverse_max_ee),
        ) != (
            forward_trim,
            reverse_trim,
            float(forward_max_ee),
            float(reverse_max_ee),
        ):
            candidates.append(
                (
                    f"search_{mode}",
                    search_forward_trim,
                    search_reverse_trim,
                    search_forward_max_ee,
                    search_reverse_max_ee,
                    f"Locally refines the {mode} seed through a small trim/EE search before final reranking.",
                )
            )

    deduped_candidates: list[tuple[str, int, int, float, float, str]] = []
    seen_param_keys: set[tuple[int, int, float, float]] = set()
    for candidate in candidates:
        mode, forward_trim, reverse_trim, forward_max_ee, reverse_max_ee, rationale = candidate
        key = (forward_trim, reverse_trim, float(forward_max_ee), float(reverse_max_ee))
        if key in seen_param_keys:
            continue
        seen_param_keys.add(key)
        deduped_candidates.append(candidate)
    candidates = deduped_candidates

    recommendations = [
        Recommendation(
            mode=mode,
            forward_trim=forward_trim,
            reverse_trim=reverse_trim,
            forward_max_expected_error=forward_max_ee,
            reverse_max_expected_error=reverse_max_ee,
            estimated_retention=0.0,
            effective_retention=0.0,
            estimated_overlap=0,
            score=0.0,
            rationale=rationale,
        )
        for mode, forward_trim, reverse_trim, forward_max_ee, reverse_max_ee, rationale in candidates
    ]
    for recommendation in recommendations:
        forward_expected_error_proxy = _estimate_expected_errors(
            profile.forward_summary,
            recommendation.forward_trim,
        )
        reverse_expected_error_proxy = (
            _estimate_expected_errors(profile.reverse_summary, recommendation.reverse_trim)
            if profile.paired
            else 0.0
        )
        evaluation = evaluate_parameters(
            profile,
            retention_estimator=retention_estimator,
            forward_trim=recommendation.forward_trim,
            reverse_trim=recommendation.reverse_trim,
            forward_max_expected_error=recommendation.forward_max_expected_error,
            reverse_max_expected_error=recommendation.reverse_max_expected_error,
            minimum_overlap=minimum_overlap,
            amplicon_length=amplicon_length,
            forward_read_length=forward_read_length,
            reverse_read_length=reverse_read_length if profile.paired else None,
        )
        recommendation.estimated_retention = evaluation.estimated_retention
        recommendation.effective_retention = evaluation.effective_retention
        recommendation.estimated_overlap = evaluation.estimated_overlap
        recommendation.overlap_margin = (
            recommendation.estimated_overlap - minimum_overlap
            if recommendation.estimated_overlap is not None else None
        )
        recommendation.merge_risk = evaluation.merge_risk
        recommendation.eligibility = evaluation.eligibility
        recommendation.exclusion_reasons = evaluation.exclusion_reasons
        recommendation.forward_expected_error_proxy = round(forward_expected_error_proxy, 3)
        recommendation.reverse_expected_error_proxy = (
            round(reverse_expected_error_proxy, 3) if profile.paired else 0.0
        )
        recommendation.retention_score_component = round(evaluation.retention_score_component, 2)
        recommendation.overlap_score_bonus = round(evaluation.overlap_score_bonus, 2)
        recommendation.expected_error_penalty = round(evaluation.expected_error_penalty, 2)
        recommendation.diagnostics = {
            "retention": evaluation.retention_diagnostics,
            "curve_mode": "p25" if profile.forward_summary and profile.forward_summary.cycle_quality_p25 else "mean",
            "forward_tail_drop": round(_tail_drop(profile.forward_summary), 2),
            "reverse_tail_drop": round(_tail_drop(profile.reverse_summary), 2)
            if profile.paired
            else 0.0,
            "forward_trim_basis": "cycle_quality",
            "reverse_trim_basis": "cycle_quality" if profile.paired else "not_applicable",
            "quality_profile_type": profile.quality_profile_type,
            "marker_type": marker_type,
            "forward_quality_cutoff": round(_quality_cutoff(profile.forward_summary) or 0.0, 1),
            "reverse_quality_cutoff": round(_quality_cutoff(profile.reverse_summary) or 0.0, 1)
            if profile.paired
            else None,
        }
        mode_adjustment = _mode_ranking_adjustment(
            profile,
            marker_type=marker_type,
            mode=recommendation.mode,
            minimum_overlap=minimum_overlap,
        )
        recommendation.score_components = {**evaluation.score_components, "candidate_family": mode_adjustment}
        recommendation.score = sum(recommendation.score_components.values())
        recommendation.rationale = _recommendation_rationale(
            recommendation,
            evaluation=evaluation,
            minimum_overlap=minimum_overlap,
        )
    recommendations.sort(key=lambda item: ({"eligible": 2, "unverified": 1, "ineligible": 0}[item.eligibility], item.score), reverse=True)
    return recommendations


def _observed_read_length(summary: ReadSummary | None) -> int | None:
    if summary is None:
        return None
    return summary.length_mode


def _recommended_trim_length(
    summary: ReadSummary | None,
    *,
    fallback: int,
    quality_profile_type: str = "unknown",
    marker_type: str = "16S",
) -> int:
    if summary is None:
        return max(fallback, 1)

    if marker_type in {"ITS", "COI"}:
        retained_fraction = 0.92 if marker_type == "ITS" else 0.88
        soft_keep = max(min(int(summary.length_mode * retained_fraction), summary.length_mode), 1)
        if summary.tail_mean_quality < 22:
            soft_keep = max(min(soft_keep - 12, summary.length_mode), 1)
        elif summary.tail_mean_quality < 26:
            soft_keep = max(min(soft_keep - 6, summary.length_mode), 1)
        return soft_keep

    cycle_based_trim = _cycle_based_trim_length(summary, quality_profile_type=quality_profile_type)
    if cycle_based_trim is not None:
        return cycle_based_trim

    tail_drop = max(summary.mean_quality - summary.tail_mean_quality, 0.0)
    if tail_drop >= 10:
        trim_penalty = 80
    elif tail_drop >= 6:
        trim_penalty = 60
    elif tail_drop >= 3:
        trim_penalty = 40
    else:
        trim_penalty = 25

    if summary.tail_mean_quality < 22:
        trim_penalty += 15
    elif summary.tail_mean_quality < 28:
        trim_penalty += 5

    return max(min(summary.length_mode - trim_penalty, summary.length_mode), 1)


def _tail_drop(summary: ReadSummary | None) -> float:
    if summary is None:
        return 0.0
    return max(summary.mean_quality - summary.tail_mean_quality, 0.0)


def _needs_aggressive_reverse_clipping(
    profile: DatasetProfile,
    *,
    marker_type: str,
) -> bool:
    if not profile.paired or marker_type not in {"16S", "18S"}:
        return False
    if profile.quality_profile_type != "illumina_standard":
        return False
    reverse_summary = profile.reverse_summary
    if reverse_summary is None:
        return False
    return (
        reverse_summary.tail_mean_quality < 15.0
        and _tail_drop(reverse_summary) >= 10.0
    )


def _should_add_figaro_like_candidate(
    profile: DatasetProfile,
    *,
    marker_type: str,
) -> bool:
    if not _needs_aggressive_reverse_clipping(profile, marker_type=marker_type):
        return False
    reverse_summary = profile.reverse_summary
    if reverse_summary is None:
        return False
    return reverse_summary.length_mode >= 250


def _should_add_figaro_standard_candidate(
    profile: DatasetProfile,
    *,
    marker_type: str,
) -> bool:
    if not profile.paired or marker_type not in {"16S", "18S"}:
        return False
    if profile.quality_profile_type != "illumina_standard":
        return False
    if _should_add_figaro_like_candidate(profile, marker_type=marker_type):
        return False
    forward_summary = profile.forward_summary
    reverse_summary = profile.reverse_summary
    if forward_summary is None or reverse_summary is None:
        return False
    return (
        reverse_summary.length_mode >= 250
        and 24.0 <= reverse_summary.tail_mean_quality <= 29.5
        and _tail_drop(reverse_summary) >= 5.0
        and forward_summary.tail_mean_quality >= 26.0
    )


def _mode_ranking_adjustment(
    profile: DatasetProfile,
    *,
    marker_type: str,
    mode: str,
    minimum_overlap: int = 20,
) -> float:
    base_mode = mode.removeprefix("search_")
    if _should_add_figaro_like_candidate(profile, marker_type=marker_type):
        if base_mode == "figaro_core":
            return 23.0
        if base_mode == "figaro_like":
            return 18.5
        if base_mode == "balanced":
            return -6.0
        if base_mode == "high_retention":
            return -10.0
    if _should_add_figaro_standard_candidate(profile, marker_type=marker_type):
        if base_mode == "figaro_refined":
            return 12.0
        if base_mode == "figaro_standard":
            return 9.0
        if base_mode == "balanced":
            return -2.0
        if base_mode == "high_retention":
            return -6.0
    if (
        profile.paired
        and marker_type in {"16S", "18S"}
        and profile.quality_profile_type == "illumina_standard"
        and profile.assay is not None
        and profile.assay.overlap_length is not None
    ):
        required_total_trim = profile.assay.overlap_length + minimum_overlap
        forward_len = _observed_read_length(profile.forward_summary) or profile.read_length_max or 250
        reverse_len = _observed_read_length(profile.reverse_summary) or profile.read_length_max or 250
        balanced_forward_trim = _recommended_trim_length(
            profile.forward_summary,
            fallback=forward_len - 50,
            quality_profile_type=profile.quality_profile_type,
            marker_type=marker_type,
        )
        balanced_reverse_trim = _recommended_trim_length(
            profile.reverse_summary,
            fallback=reverse_len - 80,
            quality_profile_type=profile.quality_profile_type,
            marker_type=marker_type,
        )
        if balanced_forward_trim + balanced_reverse_trim < required_total_trim + 12:
            if base_mode in {"figaro_overlap_refined", "figaro_bridge_refined"}:
                return 12.0
            if base_mode in {"figaro_overlap", "figaro_bridge"}:
                return 17.0
            if base_mode == "high_retention":
                return -8.0
    if mode.startswith("search_"):
        return 1.0
    return 0.0


def _refine_local_candidate(
    profile: DatasetProfile,
    *,
    marker_type: str,
    minimum_overlap: int,
    amplicon_length: int | None,
    retention_estimator: PairedRetentionEstimator | None = None,
    forward_read_length: int | None,
    reverse_read_length: int | None,
    forward_trim: int,
    reverse_trim: int,
    forward_max_expected_error: float,
    reverse_max_expected_error: float,
) -> tuple[int, int, float, float]:
    trim_deltas = [(0, 0), (-5, 0), (0, -5), (-5, -5), (5, 0), (0, 5)]
    ee_candidates = [
        (forward_max_expected_error, reverse_max_expected_error),
        (2.0, 2.0 if profile.paired else 0.0),
        (1.8, 1.8 if profile.paired else 0.0),
        (1.8, 1.6 if profile.paired else 0.0),
        (1.6, 1.4 if profile.paired else 0.0),
    ]
    best = (
        forward_trim,
        reverse_trim,
        forward_max_expected_error,
        reverse_max_expected_error,
    )
    best_score = float("-inf")
    seen: set[tuple[int, int, float, float]] = set()
    for forward_delta, reverse_delta in trim_deltas:
        candidate_forward_trim = max(forward_trim + forward_delta, 1)
        candidate_reverse_trim = max(reverse_trim + reverse_delta, 1) if profile.paired else 0
        for candidate_forward_ee, candidate_reverse_ee in ee_candidates:
            key = (
                candidate_forward_trim,
                candidate_reverse_trim,
                float(candidate_forward_ee),
                float(candidate_reverse_ee),
            )
            if key in seen:
                continue
            seen.add(key)
            evaluation = evaluate_parameters(
                profile,
                retention_estimator=retention_estimator,
                forward_trim=candidate_forward_trim,
                reverse_trim=candidate_reverse_trim,
                forward_max_expected_error=candidate_forward_ee,
                reverse_max_expected_error=candidate_reverse_ee,
                minimum_overlap=minimum_overlap,
                amplicon_length=amplicon_length,
                forward_read_length=forward_read_length,
                reverse_read_length=reverse_read_length if profile.paired else None,
            )
            if evaluation.eligibility == "ineligible":
                continue
            score = evaluation.score
            if marker_type in {"16S", "18S"} and evaluation.merge_risk == "low":
                score += max(1.8 - evaluation.expected_error_pressure, 0.0) * 2.0
            if score > best_score:
                best_score = score
                best = key
    return best


def _cycle_based_trim_length(summary: ReadSummary, *, quality_profile_type: str = "unknown") -> int | None:
    quality_curve = _conservative_quality_curve(summary, quality_profile_type=quality_profile_type)
    if not quality_curve:
        return None

    threshold = min(max(summary.mean_quality - 6.0, 22.0), 32.0)
    if quality_profile_type == "illumina_binned":
        threshold = max(threshold - 1.0, 20.0)
    elif quality_profile_type == "aviti":
        threshold = min(threshold + 0.5, 32.0)
    window = 5
    candidate: int | None = None

    for end_index in range(window - 1, len(quality_curve)):
        window_values = quality_curve[end_index - window + 1 : end_index + 1]
        window_mean = sum(window_values) / len(window_values)
        if window_mean >= threshold:
            candidate = end_index + 1

    if candidate is None:
        return max(min(int(len(quality_curve) * 0.7), summary.length_mode), 1)

    if quality_profile_type == "illumina_binned":
        safety_margin = 1 if summary.tail_mean_quality >= 25 else 4
    elif quality_profile_type == "aviti":
        safety_margin = 1 if summary.tail_mean_quality >= 25 else 3
    else:
        safety_margin = 2 if summary.tail_mean_quality >= 25 else 6
    return max(min(candidate - safety_margin, summary.length_mode), 1)


def _recommended_max_expected_error(
    summary: ReadSummary | None,
    *,
    trim_length: int,
    mode: str,
    quality_profile_type: str = "unknown",
    marker_type: str = "16S",
) -> float:
    quality_curve = _conservative_quality_curve(summary, quality_profile_type=quality_profile_type)
    if summary is None or not quality_curve:
        if mode == "strict_quality":
            return 1.0
        if mode == "high_retention":
            return 3.0
        return 2.0

    kept_cycles = quality_curve[:trim_length]
    if not kept_cycles:
        return 1.0

    tail_window = kept_cycles[-10:] if len(kept_cycles) >= 10 else kept_cycles
    kept_mean = sum(kept_cycles) / len(kept_cycles)
    kept_tail_mean = sum(tail_window) / len(tail_window)
    stability_drop = max(kept_mean - kept_tail_mean, 0.0)
    conservative_expected_errors = sum(_expected_error_from_qscore(score) for score in kept_cycles)
    ribosomal_high_confidence = _is_high_confidence_ribosomal_window(
        summary,
        trim_length=trim_length,
        marker_type=marker_type,
        quality_profile_type=quality_profile_type,
        kept_tail_mean=kept_tail_mean,
        stability_drop=stability_drop,
        conservative_expected_errors=conservative_expected_errors,
    )

    if mode == "strict_quality":
        base = 1.2
    elif mode == "high_retention":
        base = 2.8
    else:
        base = 1.8

    if marker_type == "ITS":
        if mode == "strict_quality":
            base = 1.6
        elif mode == "high_retention":
            base = 3.4
        else:
            base = 2.4
    elif marker_type == "COI":
        if mode == "strict_quality":
            base = 1.4
        elif mode == "high_retention":
            base = 3.0
        else:
            base = 2.0

    if kept_tail_mean >= 32 and stability_drop <= 2.5:
        adjustment = -0.3
    elif kept_tail_mean >= 28 and stability_drop <= 4.0:
        adjustment = 0.0
    elif kept_tail_mean >= 24 and stability_drop <= 6.0:
        adjustment = 0.4
    else:
        adjustment = 0.8

    value = max(base + adjustment, conservative_expected_errors)
    if quality_profile_type == "illumina_binned":
        value += 0.2
    elif quality_profile_type == "aviti":
        value -= 0.1
    if ribosomal_high_confidence:
        if mode == "strict_quality":
            value -= 1.1
        elif mode == "balanced":
            value -= 0.4
        else:
            value -= 0.2
    if marker_type == "ITS":
        if mode == "strict_quality":
            return round(min(max(value, 1.4), 2.2), 1)
        if mode == "high_retention":
            return round(min(max(value, 2.2), 4.5), 1)
        return round(min(max(value, 1.6), 3.8), 1)
    if marker_type == "COI":
        if mode == "strict_quality":
            return round(min(max(value, 1.2), 2.0), 1)
        if mode == "high_retention":
            return round(min(max(value, 2.0), 4.2), 1)
        return round(min(max(value, 1.4), 3.4), 1)
    if ribosomal_high_confidence:
        if mode == "strict_quality":
            return round(min(max(value, 0.5), 1.2), 1)
        if mode == "high_retention":
            return round(min(max(value, 1.6), 3.2), 1)
        return round(min(max(value, 0.8), 2.2), 1)
    if mode == "strict_quality":
        return round(min(max(value, 1.2), 1.8), 1)
    if mode == "high_retention":
        return round(min(max(value, 2.0), 4.0), 1)
    return round(min(max(value, 1.2), 3.2), 1)


def _is_high_confidence_ribosomal_window(
    summary: ReadSummary | None,
    *,
    trim_length: int,
    marker_type: str,
    quality_profile_type: str,
    kept_tail_mean: float,
    stability_drop: float,
    conservative_expected_errors: float,
) -> bool:
    if summary is None or marker_type not in {"16S", "18S"}:
        return False
    if quality_profile_type == "illumina_binned":
        return False
    retained_fraction = trim_length / max(summary.length_mode, 1)
    return (
        retained_fraction >= 0.9
        and kept_tail_mean >= 30.0
        and stability_drop <= 2.5
        and conservative_expected_errors <= 0.2
    )


def _is_ultra_strict_ribosomal_profile(
    profile: DatasetProfile,
    *,
    minimum_overlap: int,
    amplicon_length: int | None,
    forward_read_length: int | None,
    reverse_read_length: int | None,
) -> bool:
    if not profile.paired or profile.quality_profile_type == "illumina_binned":
        return False
    marker_type = profile.assay.marker_type if profile.assay is not None else "16S"
    if marker_type not in {"16S", "18S"}:
        return False
    forward = profile.forward_summary
    reverse = profile.reverse_summary
    if forward is None or reverse is None:
        return False
    if amplicon_length is None or forward_read_length is None or reverse_read_length is None:
        return False
    overlap_margin = (forward_read_length + reverse_read_length - amplicon_length) - minimum_overlap
    if overlap_margin < 80:
        return False
    tail_gap = abs(forward.tail_mean_quality - reverse.tail_mean_quality)
    mean_gap = abs(forward.mean_quality - reverse.mean_quality)
    forward_curve = _conservative_quality_curve(forward, quality_profile_type=profile.quality_profile_type)
    reverse_curve = _conservative_quality_curve(reverse, quality_profile_type=profile.quality_profile_type)
    forward_ee = sum(_expected_error_from_qscore(score) for score in forward_curve[: max(int(forward.length_mode * 0.92), 1)])
    reverse_ee = sum(_expected_error_from_qscore(score) for score in reverse_curve[: max(int(reverse.length_mode * 0.92), 1)])
    return (
        min(forward.tail_mean_quality, reverse.tail_mean_quality) >= 30.0
        and tail_gap <= 2.0
        and mean_gap <= 2.0
        and max(_tail_drop(forward), _tail_drop(reverse)) <= 3.0
        and max(forward_ee, reverse_ee) <= 0.25
    )


def _conservative_quality_curve(
    summary: ReadSummary | None,
    *,
    quality_profile_type: str = "unknown",
) -> list[float]:
    if summary is None:
        return []
    if quality_profile_type == "illumina_binned":
        if summary.cycle_mean_quality:
            return _smooth_quality_curve(summary.cycle_mean_quality, window=5)
    if summary.cycle_quality_p25:
        return summary.cycle_quality_p25
    return summary.cycle_mean_quality


def _smooth_quality_curve(curve: list[float], *, window: int) -> list[float]:
    if not curve or window <= 1:
        return curve

    radius = window // 2
    smoothed: list[float] = []
    for index in range(len(curve)):
        start = max(index - radius, 0)
        end = min(index + radius + 1, len(curve))
        window_values = curve[start:end]
        smoothed.append(sum(window_values) / len(window_values))
    return smoothed


def _expected_error_from_qscore(qscore: float) -> float:
    return 10 ** (-qscore / 10.0)


def _estimate_expected_errors(summary: ReadSummary | None, trim_length: int) -> float:
    curve = _conservative_quality_curve(summary)
    if not curve:
        return 0.0
    return sum(_expected_error_from_qscore(score) for score in curve[:trim_length])


def _quality_cutoff(summary: ReadSummary | None) -> float | None:
    curve = _conservative_quality_curve(summary)
    if not curve:
        return None
    return min(max(sum(curve) / len(curve) - 6.0, 22.0), 32.0)


def _recommendation_rationale(
    recommendation: Recommendation,
    *,
    evaluation: EvaluationResult,
    minimum_overlap: int,
) -> str:
    overlap_margin = (
        recommendation.estimated_overlap - minimum_overlap
        if recommendation.estimated_overlap is not None
        else None
    )
    parts = [recommendation.rationale]
    if overlap_margin is not None:
        parts.append(f"Overlap margin is {overlap_margin} bases.")
    if recommendation.forward_expected_error_proxy is not None:
        parts.append(
            f"Conservative EE proxy stays near F={recommendation.forward_expected_error_proxy}"
        )
    if recommendation.reverse_expected_error_proxy is not None and recommendation.reverse_trim > 0:
        parts.append(f"and R={recommendation.reverse_expected_error_proxy}.")
    if evaluation.merge_risk in {"critical", "high"}:
        parts.append(f"Merge risk is currently {evaluation.merge_risk}.")
    return " ".join(parts)


def summarize_user_parameter_comparison(
    evaluation: EvaluationResult,
    recommendations: list[Recommendation],
) -> dict[str, object]:
    ranked = sorted((r for r in recommendations if r.eligibility == "eligible"),
                    key=lambda item: item.score, reverse=True)
    rank = 1
    for recommendation in ranked:
        if evaluation.score < recommendation.score:
            rank += 1

    best = ranked[0] if ranked else None
    closest = None
    if ranked:
        closest = min(
            ranked,
            key=lambda item: (
                abs(item.forward_trim - evaluation.forward_trim)
                + abs(item.reverse_trim - evaluation.reverse_trim),
                abs(item.forward_max_expected_error - evaluation.forward_max_expected_error)
                + abs(item.reverse_max_expected_error - evaluation.reverse_max_expected_error),
            ),
        )

    better_modes = [item.mode for item in ranked if item.score > evaluation.score]
    worse_modes = [item.mode for item in ranked if item.score < evaluation.score]

    comparison = {
        "rank_if_included": rank if evaluation.eligibility == "eligible" else None,
        "recommendation_count": len(ranked),
        "outranked_by": better_modes,
        "outperforms": worse_modes,
    }
    if best is not None:
        comparison["best_mode"] = best.mode
        comparison["score_delta_vs_best"] = round(evaluation.score - best.score, 2)
    if closest is not None:
        comparison["closest_mode"] = closest.mode
        comparison["score_delta_vs_closest"] = round(evaluation.score - closest.score, 2)
        comparison["trim_delta_vs_closest"] = {
            "forward": evaluation.forward_trim - closest.forward_trim,
            "reverse": evaluation.reverse_trim - closest.reverse_trim,
        }
        comparison["max_ee_delta_vs_closest"] = {
            "forward": round(
                evaluation.forward_max_expected_error - closest.forward_max_expected_error, 2
            ),
            "reverse": round(
                evaluation.reverse_max_expected_error - closest.reverse_max_expected_error, 2
            ),
        }
    return comparison


def evaluate_parameters(
    profile: DatasetProfile,
    *,
    forward_trim: int,
    reverse_trim: int,
    forward_max_expected_error: float,
    reverse_max_expected_error: float,
    minimum_overlap: int,
    amplicon_length: int | None = None,
    forward_read_length: int | None = None,
    reverse_read_length: int | None = None,
    retention_estimator: PairedRetentionEstimator | None = None,
) -> EvaluationResult:
    warnings: list[str] = []
    paired = profile.paired
    marker_type = profile.assay.marker_type if profile.assay is not None else "16S"
    if not isinstance(minimum_overlap, int) or minimum_overlap < 1:
        raise ValueError("minimum_overlap must be a positive integer.")
    for name, value in (("forward_trim", forward_trim), ("reverse_trim", reverse_trim)):
        if (name == "forward_trim" or paired) and (not isinstance(value, int) or value <= 0):
            raise ValueError(f"{name} must be a positive integer.")
    for value in (forward_max_expected_error, reverse_max_expected_error):
        if not math.isfinite(value) or value < 0:
            raise ValueError("maxEE must be finite and nonnegative.")
    if amplicon_length is not None and (not isinstance(amplicon_length, int) or amplicon_length <= 0):
        raise ValueError("amplicon_length must be a positive integer.")
    exclusion_reasons = []
    for label, trim, summary, supplied_length in (
        ("forward", forward_trim, profile.forward_summary, forward_read_length),
        ("reverse", reverse_trim, profile.reverse_summary, reverse_read_length),
    ):
        if label == "reverse" and not paired:
            continue
        limit = summary.length_max if summary is not None else supplied_length
        if limit is not None and trim > limit:
            exclusion_reasons.append(f"{label}_trim_exceeds_observed_length")
            warnings.append(f"{label.capitalize()} trim exceeds the maximum observed read length.")
    if any(w.severity == "error" for w in profile.warnings):
        exclusion_reasons.append("input_profile_has_errors")

    estimated_overlap: int | None = None
    merge_risk = "not_applicable"
    if paired:
        if (
            amplicon_length is None
            or forward_read_length is None
            or reverse_read_length is None
        ):
            warnings.append(
                "Amplicon length and both read lengths are required to estimate overlap on paired-end data."
            )
            merge_risk = "unknown"
        else:
            estimated_overlap = forward_trim + reverse_trim - amplicon_length
            merge_margin = estimated_overlap - minimum_overlap
            if merge_margin < 0:
                merge_risk = "critical"
                exclusion_reasons.append("insufficient_overlap")
                warnings.append("Estimated overlap is below the requested minimum overlap.")
            elif merge_margin < 5:
                merge_risk = "high"
            elif merge_margin < 15:
                merge_risk = "moderate"
            else:
                merge_risk = "low"

    pressure_terms = [forward_max_expected_error]
    if paired:
        pressure_terms.append(reverse_max_expected_error)
    expected_error_pressure = sum(pressure_terms) / len(pressure_terms)
    overlap_cap = _short_amplicon_overlap_cap(
        amplicon_length=amplicon_length,
        forward_read_length=forward_read_length,
        reverse_read_length=reverse_read_length,
        paired=paired,
    )

    if forward_read_length is None or forward_read_length <= 0:
        forward_ratio = min(max(forward_trim / 250.0, 0.0), 1.0)
    else:
        forward_ratio = min(max(forward_trim / forward_read_length, 0.0), 1.0)

    length_ratios = [forward_ratio]
    if paired:
        if reverse_read_length is None or reverse_read_length <= 0:
            reverse_ratio = min(max(reverse_trim / 250.0, 0.0), 1.0)
        else:
            reverse_ratio = min(max(reverse_trim / reverse_read_length, 0.0), 1.0)
        length_ratios.append(reverse_ratio)

    mean_length_ratio = sum(length_ratios) / len(length_ratios)
    retention = 0.45 + (mean_length_ratio * 0.5)
    effective_retention = retention
    effective_retention -= max(expected_error_pressure - 1.0, 0.0) * 0.08
    effective_retention += max(1.0 - expected_error_pressure, 0.0) * 0.03
    if estimated_overlap is not None and estimated_overlap < minimum_overlap:
        effective_retention -= min((minimum_overlap - estimated_overlap) * 0.02, 0.30)
    retention = min(max(retention, 0.01), 0.99)
    effective_retention = min(max(effective_retention, 0.01), 0.99)
    retention_diagnostics = {"model": "legacy_heuristic"}
    if retention_estimator is not None:
        if not paired:
            raise ValueError("Empirical paired retention requires paired input.")
        retention_diagnostics = retention_estimator.estimate(
            forward_trim, reverse_trim, forward_max_expected_error, reverse_max_expected_error
        )
        retention = retention_diagnostics["fraction"]
        effective_retention = retention
        if retention == 0:
            exclusion_reasons.append("no_sampled_pairs_pass_filter")
    quality_regime = _quality_priority_regime(
        profile,
        paired=paired,
        merge_risk=merge_risk,
        expected_error_pressure=expected_error_pressure,
        estimated_overlap=estimated_overlap,
        minimum_overlap=minimum_overlap,
    )

    score, retention_component, overlap_bonus, error_penalty = score_breakdown(
        estimated_retention=effective_retention,
        forward_max_expected_error=forward_max_expected_error,
        reverse_max_expected_error=reverse_max_expected_error if paired else 1.0,
        estimated_overlap=estimated_overlap or 0,
        minimum_overlap=minimum_overlap,
    )
    overlap_bonus = _overlap_bonus(
        estimated_overlap=estimated_overlap or 0,
        minimum_overlap=minimum_overlap,
        overlap_cap=overlap_cap,
    )
    specificity_penalty = _specificity_penalty(
        marker_type=marker_type,
        paired=paired,
        merge_risk=merge_risk,
        expected_error_pressure=expected_error_pressure,
    )
    retention_component, overlap_bonus, error_penalty = _apply_priority_regime(
        quality_regime=quality_regime,
        retention_component=retention_component,
        overlap_bonus=overlap_bonus,
        error_penalty=error_penalty,
        expected_error_pressure=expected_error_pressure,
    )
    error_penalty += specificity_penalty
    community_adjustment = _community_preservation_adjustment(
        marker_type=marker_type,
        paired=paired,
        merge_risk=merge_risk,
        quality_regime=quality_regime,
        expected_error_pressure=expected_error_pressure,
    )
    merge_penalty = _merge_risk_penalty(merge_risk)
    score = retention_component + overlap_bonus - error_penalty + community_adjustment - merge_penalty

    eligibility = "ineligible" if exclusion_reasons else "unverified" if merge_risk == "unknown" else "eligible"
    if exclusion_reasons:
        quality_verdict = "unsafe"
    elif eligibility == "unverified":
        quality_verdict = "unverified"
    elif score >= 90 and expected_error_pressure <= 2.0:
        quality_verdict = "strong"
    elif score >= 75:
        quality_verdict = "usable"
    else:
        quality_verdict = "risky"

    return EvaluationResult(
        forward_trim=forward_trim,
        reverse_trim=reverse_trim if paired else 0,
        forward_max_expected_error=forward_max_expected_error,
        reverse_max_expected_error=reverse_max_expected_error if paired else 0.0,
        estimated_retention=retention,
        effective_retention=effective_retention,
        estimated_overlap=estimated_overlap,
        merge_risk=merge_risk,
        expected_error_pressure=expected_error_pressure,
        score=score,
        retention_score_component=retention_component,
        overlap_score_bonus=overlap_bonus,
        expected_error_penalty=error_penalty,
        quality_verdict=quality_verdict,
        warnings=warnings,
        retention_diagnostics=retention_diagnostics,
        eligibility=eligibility,
        exclusion_reasons=exclusion_reasons,
        score_components={"retention": retention_component, "overlap": overlap_bonus,
                          "expected_error": -error_penalty,
                          "heuristic_community_adjustment": community_adjustment,
                          "merge_risk": -merge_penalty},
    )


def _specificity_penalty(
    *,
    marker_type: str,
    paired: bool,
    merge_risk: str,
    expected_error_pressure: float,
) -> float:
    if not paired or marker_type not in {"16S", "18S"}:
        return 0.0
    if merge_risk != "low":
        return 0.0
    pressure_above_target = max(expected_error_pressure - 0.8, 0.0)
    return pressure_above_target**2 * 13.0


def _quality_priority_regime(
    profile: DatasetProfile,
    *,
    paired: bool,
    merge_risk: str,
    expected_error_pressure: float,
    estimated_overlap: int | None,
    minimum_overlap: int,
) -> str:
    marker_type = profile.assay.marker_type if profile.assay is not None else "16S"
    if not paired:
        return "mixed"
    if merge_risk in {"critical", "high", "unknown"}:
        return "fragile"
    if marker_type not in {"16S", "18S"}:
        return "mixed"
    overlap_margin = (
        (estimated_overlap - minimum_overlap) if estimated_overlap is not None else None
    )
    forward_tail = profile.forward_summary.tail_mean_quality if profile.forward_summary else 0.0
    reverse_tail = profile.reverse_summary.tail_mean_quality if profile.reverse_summary else 0.0
    if (
        profile.quality_profile_type == "illumina_standard"
        and overlap_margin is not None
        and 0 <= overlap_margin <= 15
        and min(forward_tail, reverse_tail) >= 18.0
    ):
        return "overlap_sensitive"
    if (
        profile.quality_profile_type != "illumina_binned"
        and overlap_margin is not None
        and overlap_margin >= 20
        and min(forward_tail, reverse_tail) >= 28.0
        and expected_error_pressure <= 1.2
    ):
        return "high_confidence"
    if min(forward_tail, reverse_tail) < 22.0 or expected_error_pressure >= 2.0:
        return "fragile"
    return "mixed"


def _apply_priority_regime(
    *,
    quality_regime: str,
    retention_component: float,
    overlap_bonus: float,
    error_penalty: float,
    expected_error_pressure: float,
) -> tuple[float, float, float]:
    if quality_regime == "high_confidence":
        error_penalty *= 1.5
        error_penalty += max(expected_error_pressure - 0.75, 0.0) * 20.0
    elif quality_regime == "overlap_sensitive":
        retention_component *= 1.05
        overlap_bonus *= 1.1
        error_penalty *= 0.45
    elif quality_regime == "fragile":
        retention_component *= 1.03
        error_penalty *= 0.9
    return retention_component, overlap_bonus, error_penalty


def _community_preservation_adjustment(
    *,
    marker_type: str,
    paired: bool,
    merge_risk: str,
    quality_regime: str,
    expected_error_pressure: float,
) -> float:
    if not paired or marker_type not in {"16S", "18S"}:
        return 0.0
    if merge_risk in {"critical", "high"}:
        return 0.0

    if quality_regime == "high_confidence":
        target = 0.10
        span = 0.10
        adjustment = 4.0 - (((expected_error_pressure - target) / span) ** 2) * 4.0
        if expected_error_pressure < 0.05:
            adjustment -= 3.0
        return adjustment

    if quality_regime == "overlap_sensitive":
        target = 2.2
        span = 1.0
        adjustment = 3.5 - (((expected_error_pressure - target) / span) ** 2) * 2.5
        if expected_error_pressure < 1.2:
            adjustment -= 1.5
        return adjustment

    if quality_regime == "fragile":
        target = 2.0
        span = 0.8
        adjustment = 3.0 - (((expected_error_pressure - target) / span) ** 2) * 3.0
        if expected_error_pressure < 1.4:
            adjustment -= 2.0
        return adjustment

    target = 1.2
    span = 0.6
    return 1.5 - (((expected_error_pressure - target) / span) ** 2) * 1.5


def _merge_risk_penalty(merge_risk: str) -> float:
    if merge_risk == "critical":
        return 160.0
    if merge_risk == "high":
        return 55.0
    if merge_risk == "moderate":
        return 12.0
    return 0.0
