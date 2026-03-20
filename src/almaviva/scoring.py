"""Scoring and recommendation logic."""

from __future__ import annotations

from .models import DatasetProfile, EvaluationResult, ReadSummary, Recommendation


def score_candidate(
    *,
    estimated_retention: float,
    forward_max_expected_error: float,
    reverse_max_expected_error: float,
    estimated_overlap: int,
    minimum_overlap: int,
) -> float:
    overlap_bonus = min(max(estimated_overlap - minimum_overlap, 0), 48) * 0.25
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
    overlap_bonus = min(max(estimated_overlap - minimum_overlap, 0), 48) * 0.25
    error_penalty = (forward_max_expected_error - 1.0) ** 2 + (
        reverse_max_expected_error - 1.0
    ) ** 2
    score = retention_component + overlap_bonus - error_penalty
    return score, retention_component, overlap_bonus, error_penalty


def make_stub_recommendations(
    profile: DatasetProfile,
    *,
    minimum_overlap: int,
) -> list[Recommendation]:
    forward_read_length = _observed_read_length(profile.forward_summary) or profile.read_length_max or 250
    reverse_read_length = (
        _observed_read_length(profile.reverse_summary) or profile.read_length_max or 250
    )
    amplicon_length = profile.assay.amplicon_length if profile.assay is not None else None

    balanced_forward_trim = _recommended_trim_length(
        profile.forward_summary,
        fallback=forward_read_length - 50,
    )
    balanced_reverse_trim = (
        _recommended_trim_length(
            profile.reverse_summary,
            fallback=reverse_read_length - 80,
        )
        if profile.paired
        else 0
    )

    strict_forward_trim = max(balanced_forward_trim - 15, 1)
    reverse_tail_drop = _tail_drop(profile.reverse_summary)
    strict_reverse_offset = 33 if profile.paired and reverse_tail_drop >= 10 else 20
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
    )
    balanced_reverse_max_ee = (
        _recommended_max_expected_error(
            profile.reverse_summary,
            trim_length=balanced_reverse_trim,
            mode="balanced",
        )
        if profile.paired
        else 0.0
    )
    strict_forward_max_ee = _recommended_max_expected_error(
        profile.forward_summary,
        trim_length=strict_forward_trim,
        mode="strict_quality",
    )
    strict_reverse_max_ee = (
        _recommended_max_expected_error(
            profile.reverse_summary,
            trim_length=strict_reverse_trim,
            mode="strict_quality",
        )
        if profile.paired
        else 0.0
    )
    retention_forward_max_ee = _recommended_max_expected_error(
        profile.forward_summary,
        trim_length=retention_forward_trim,
        mode="high_retention",
    )
    retention_reverse_max_ee = (
        _recommended_max_expected_error(
            profile.reverse_summary,
            trim_length=retention_reverse_trim,
            mode="high_retention",
        )
        if profile.paired
        else 0.0
    )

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

    balanced = Recommendation(
        mode=candidates[0][0],
        forward_trim=candidates[0][1],
        reverse_trim=candidates[0][2],
        forward_max_expected_error=candidates[0][3],
        reverse_max_expected_error=candidates[0][4],
        estimated_retention=0.0,
        effective_retention=0.0,
        estimated_overlap=0,
        score=0.0,
        rationale=candidates[0][5],
    )
    strict = Recommendation(
        mode=candidates[1][0],
        forward_trim=candidates[1][1],
        reverse_trim=candidates[1][2],
        forward_max_expected_error=candidates[1][3],
        reverse_max_expected_error=candidates[1][4],
        estimated_retention=0.0,
        effective_retention=0.0,
        estimated_overlap=0,
        score=0.0,
        rationale=candidates[1][5],
    )
    high_retention = Recommendation(
        mode=candidates[2][0],
        forward_trim=candidates[2][1],
        reverse_trim=candidates[2][2],
        forward_max_expected_error=candidates[2][3],
        reverse_max_expected_error=candidates[2][4],
        estimated_retention=0.0,
        effective_retention=0.0,
        estimated_overlap=0,
        score=0.0,
        rationale=candidates[2][5],
    )
    recommendations = [balanced, strict, high_retention]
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
        recommendation.estimated_overlap = evaluation.estimated_overlap or 0
        recommendation.overlap_margin = (
            recommendation.estimated_overlap - minimum_overlap if profile.paired else None
        )
        recommendation.merge_risk = evaluation.merge_risk
        recommendation.forward_expected_error_proxy = round(forward_expected_error_proxy, 3)
        recommendation.reverse_expected_error_proxy = (
            round(reverse_expected_error_proxy, 3) if profile.paired else 0.0
        )
        recommendation.retention_score_component = round(evaluation.retention_score_component, 2)
        recommendation.overlap_score_bonus = round(evaluation.overlap_score_bonus, 2)
        recommendation.expected_error_penalty = round(evaluation.expected_error_penalty, 2)
        recommendation.diagnostics = {
            "curve_mode": "p25" if profile.forward_summary and profile.forward_summary.cycle_quality_p25 else "mean",
            "forward_tail_drop": round(_tail_drop(profile.forward_summary), 2),
            "reverse_tail_drop": round(_tail_drop(profile.reverse_summary), 2)
            if profile.paired
            else 0.0,
            "forward_trim_basis": "cycle_quality",
            "reverse_trim_basis": "cycle_quality" if profile.paired else "not_applicable",
            "forward_quality_cutoff": round(_quality_cutoff(profile.forward_summary) or 0.0, 1),
            "reverse_quality_cutoff": round(_quality_cutoff(profile.reverse_summary) or 0.0, 1)
            if profile.paired
            else None,
        }
        recommendation.score = evaluation.score
        recommendation.rationale = _recommendation_rationale(
            recommendation,
            evaluation=evaluation,
            minimum_overlap=minimum_overlap,
        )
    recommendations.sort(key=lambda item: item.score, reverse=True)
    return recommendations


def _observed_read_length(summary: ReadSummary | None) -> int | None:
    if summary is None:
        return None
    return summary.length_mode


def _recommended_trim_length(summary: ReadSummary | None, *, fallback: int) -> int:
    if summary is None:
        return max(fallback, 1)

    cycle_based_trim = _cycle_based_trim_length(summary)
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


def _cycle_based_trim_length(summary: ReadSummary) -> int | None:
    quality_curve = _conservative_quality_curve(summary)
    if not quality_curve:
        return None

    threshold = min(max(summary.mean_quality - 6.0, 22.0), 32.0)
    window = 5
    candidate: int | None = None

    for end_index in range(window - 1, len(quality_curve)):
        window_values = quality_curve[end_index - window + 1 : end_index + 1]
        window_mean = sum(window_values) / len(window_values)
        if window_mean >= threshold:
            candidate = end_index + 1

    if candidate is None:
        return max(min(int(len(quality_curve) * 0.7), summary.length_mode), 1)

    safety_margin = 2 if summary.tail_mean_quality >= 25 else 6
    return max(min(candidate - safety_margin, summary.length_mode), 1)


def _recommended_max_expected_error(
    summary: ReadSummary | None,
    *,
    trim_length: int,
    mode: str,
) -> float:
    quality_curve = _conservative_quality_curve(summary)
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

    if mode == "strict_quality":
        base = 1.2
    elif mode == "high_retention":
        base = 2.8
    else:
        base = 1.8

    if kept_tail_mean >= 32 and stability_drop <= 2.5:
        adjustment = -0.3
    elif kept_tail_mean >= 28 and stability_drop <= 4.0:
        adjustment = 0.0
    elif kept_tail_mean >= 24 and stability_drop <= 6.0:
        adjustment = 0.4
    else:
        adjustment = 0.8

    value = max(base + adjustment, conservative_expected_errors)
    if mode == "strict_quality":
        return round(min(max(value, 1.2), 1.8), 1)
    if mode == "high_retention":
        return round(min(max(value, 2.0), 4.0), 1)
    return round(min(max(value, 1.2), 3.2), 1)


def _conservative_quality_curve(summary: ReadSummary | None) -> list[float]:
    if summary is None:
        return []
    if summary.cycle_quality_p25:
        return summary.cycle_quality_p25
    return summary.cycle_mean_quality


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
) -> EvaluationResult:
    warnings: list[str] = []
    paired = profile.paired

    if forward_trim <= 0:
        warnings.append("Forward trim must be greater than zero to retain sequence.")
    if paired and reverse_trim <= 0:
        warnings.append("Reverse trim must be greater than zero for paired-end evaluation.")
    if forward_max_expected_error <= 0:
        warnings.append("Forward max expected error should be greater than zero.")
    if paired and reverse_max_expected_error <= 0:
        warnings.append(
            "Reverse max expected error should be greater than zero for paired-end data."
        )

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
            if forward_trim > forward_read_length:
                warnings.append("Forward trim exceeds the observed forward read length.")
            if reverse_trim > reverse_read_length:
                warnings.append("Reverse trim exceeds the observed reverse read length.")
            estimated_overlap = forward_trim + reverse_trim - amplicon_length
            merge_margin = estimated_overlap - minimum_overlap
            if merge_margin < 0:
                merge_risk = "critical"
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

    score, retention_component, overlap_bonus, error_penalty = score_breakdown(
        estimated_retention=effective_retention,
        forward_max_expected_error=forward_max_expected_error,
        reverse_max_expected_error=reverse_max_expected_error if paired else 1.0,
        estimated_overlap=estimated_overlap or 0,
        minimum_overlap=minimum_overlap,
    )

    if merge_risk == "critical" or any(
        "below the requested minimum overlap" in item for item in warnings
    ):
        quality_verdict = "unsafe"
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
    )
