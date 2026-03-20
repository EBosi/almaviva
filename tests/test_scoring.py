from pathlib import Path

from almaviva.models import AssayContext, DatasetProfile, ReadSummary
from almaviva.qc import infer_profile
from almaviva.scoring import (
    evaluate_parameters,
    make_stub_recommendations,
    score_candidate,
)


def _profile_with_summaries(
    *,
    forward_curve: list[float],
    reverse_curve: list[float],
    amplicon_length: int = 372,
) -> DatasetProfile:
    return DatasetProfile(
        sample_count=1,
        forward_read_count=1,
        reverse_read_count=1,
        paired=True,
        read_length_min=len(forward_curve),
        read_length_max=len(forward_curve),
        forward_summary=ReadSummary(
            file_count=1,
            sampled_reads=500,
            length_min=len(forward_curve),
            length_max=len(forward_curve),
            length_mode=len(forward_curve),
            quality_ascii_min=40,
            quality_ascii_max=71,
            quality_encoding="phred33",
            quality_value_count=32,
            mean_quality=sum(forward_curve) / len(forward_curve),
            tail_mean_quality=sum(forward_curve[-25:]) / min(25, len(forward_curve)),
            cycle_mean_quality=forward_curve,
            cycle_quality_p25=forward_curve,
        ),
        reverse_summary=ReadSummary(
            file_count=1,
            sampled_reads=500,
            length_min=len(reverse_curve),
            length_max=len(reverse_curve),
            length_mode=len(reverse_curve),
            quality_ascii_min=40,
            quality_ascii_max=71,
            quality_encoding="phred33",
            quality_value_count=32,
            mean_quality=sum(reverse_curve) / len(reverse_curve),
            tail_mean_quality=sum(reverse_curve[-25:]) / min(25, len(reverse_curve)),
            cycle_mean_quality=reverse_curve,
            cycle_quality_p25=reverse_curve,
        ),
        assay=AssayContext(amplicon_length=amplicon_length),
    )


def test_score_candidate_rewards_retention_and_overlap() -> None:
    strong = score_candidate(
        estimated_retention=0.90,
        forward_max_expected_error=1.0,
        reverse_max_expected_error=1.0,
        estimated_overlap=30,
        minimum_overlap=20,
    )
    weak = score_candidate(
        estimated_retention=0.70,
        forward_max_expected_error=3.0,
        reverse_max_expected_error=3.0,
        estimated_overlap=20,
        minimum_overlap=20,
    )
    assert strong > weak


def test_stub_recommendations_are_sorted_descending() -> None:
    profile = _profile_with_summaries(
        forward_curve=[36.0] * 240 + [33.0] * 35 + [28.0] * 26,
        reverse_curve=[34.0] * 180 + [26.0] * 30 + [17.0] * 91,
    )
    recommendations = make_stub_recommendations(profile, minimum_overlap=20)
    scores = [item.score for item in recommendations]
    assert scores == sorted(scores, reverse=True)
    by_mode = {item.mode: item for item in recommendations}
    assert set(by_mode) == {"balanced", "strict_quality", "high_retention"}
    assert by_mode["strict_quality"].reverse_trim < by_mode["balanced"].reverse_trim
    assert by_mode["balanced"].reverse_trim < by_mode["high_retention"].reverse_trim
    assert by_mode["strict_quality"].forward_max_expected_error < by_mode["balanced"].forward_max_expected_error
    assert by_mode["high_retention"].forward_max_expected_error > by_mode["balanced"].forward_max_expected_error
    assert by_mode["strict_quality"].reverse_max_expected_error <= by_mode["balanced"].reverse_max_expected_error
    assert by_mode["balanced"].reverse_max_expected_error <= by_mode["high_retention"].reverse_max_expected_error
    assert all(item.estimated_overlap >= 20 for item in recommendations)
    assert all(item.overlap_margin is not None for item in recommendations)
    assert all(item.merge_risk in {"low", "moderate", "high", "critical"} for item in recommendations)
    assert all(item.forward_expected_error_proxy is not None for item in recommendations)
    assert all(item.retention_score_component is not None for item in recommendations)
    assert all(item.overlap_score_bonus is not None for item in recommendations)
    assert all(item.expected_error_penalty is not None for item in recommendations)
    assert all("curve_mode" in item.diagnostics for item in recommendations)
    assert by_mode["strict_quality"].estimated_retention < by_mode["balanced"].estimated_retention
    assert by_mode["balanced"].estimated_retention < by_mode["high_retention"].estimated_retention
    assert by_mode["high_retention"].effective_retention <= by_mode["high_retention"].estimated_retention
    assert abs(
        by_mode["balanced"].score
        - (
            by_mode["balanced"].retention_score_component
            + by_mode["balanced"].overlap_score_bonus
            - by_mode["balanced"].expected_error_penalty
        )
    ) < 0.05


def test_recommendations_trim_reverse_more_aggressively_when_reverse_collapses_early() -> None:
    profile = _profile_with_summaries(
        forward_curve=[36.0] * 260 + [31.0] * 41,
        reverse_curve=[34.0] * 130 + [24.0] * 25 + [16.0] * 146,
    )

    recommendations = make_stub_recommendations(profile, minimum_overlap=20)
    by_mode = {item.mode: item for item in recommendations}

    assert by_mode["balanced"].reverse_trim < 170
    assert by_mode["balanced"].forward_trim > by_mode["balanced"].reverse_trim
    assert by_mode["strict_quality"].reverse_max_expected_error <= 1.2


def test_recommendations_warn_when_overlap_margin_is_tight() -> None:
    profile = _profile_with_summaries(
        forward_curve=[35.0] * 230 + [28.0] * 71,
        reverse_curve=[33.0] * 170 + [23.0] * 131,
        amplicon_length=560,
    )

    recommendations = make_stub_recommendations(profile, minimum_overlap=20)

    assert any(item.merge_risk in {"high", "moderate"} for item in recommendations)
    assert any("Overlap margin is" in item.rationale for item in recommendations)


def test_short_dataset_regression_recommends_figaro_beating_profile() -> None:
    data_dir = Path(__file__).parent / "sequences" / "short"
    profile = infer_profile(data_dir)
    profile.assay = AssayContext(
        forward_primer="GTGYCAGCMGCCGCGGTAA",
        reverse_primer="CCGYCAATTYMTTTRAGTTT",
        amplicon_length=372,
    )

    recommendations = make_stub_recommendations(profile, minimum_overlap=20)
    winner = recommendations[0]

    assert winner.mode == "strict_quality"
    assert winner.forward_trim == 248
    assert winner.reverse_trim == 183
    assert winner.forward_max_expected_error == 1.2
    assert winner.reverse_max_expected_error == 1.2


def test_evaluate_parameters_flags_unsafe_overlap_for_paired_reads() -> None:
    profile = DatasetProfile(
        sample_count=1,
        forward_read_count=100,
        reverse_read_count=100,
        paired=True,
        read_length_min=250,
        read_length_max=250,
    )

    result = evaluate_parameters(
        profile,
        forward_trim=180,
        reverse_trim=170,
        forward_max_expected_error=2.0,
        reverse_max_expected_error=2.0,
        minimum_overlap=20,
        amplicon_length=360,
        forward_read_length=250,
        reverse_read_length=250,
    )

    assert result.estimated_overlap == -10
    assert result.merge_risk == "critical"
    assert result.quality_verdict == "unsafe"
    assert any("minimum overlap" in item for item in result.warnings)


def test_evaluate_parameters_reports_unknown_merge_risk_without_lengths() -> None:
    profile = DatasetProfile(
        sample_count=1,
        forward_read_count=100,
        reverse_read_count=100,
        paired=True,
        read_length_min=250,
        read_length_max=250,
    )

    result = evaluate_parameters(
        profile,
        forward_trim=220,
        reverse_trim=200,
        forward_max_expected_error=1.5,
        reverse_max_expected_error=1.5,
        minimum_overlap=20,
    )

    assert result.estimated_overlap is None
    assert result.merge_risk == "unknown"
    assert any("required to estimate overlap" in item for item in result.warnings)


def test_evaluate_parameters_handles_single_end_without_reverse_metrics() -> None:
    profile = DatasetProfile(
        sample_count=1,
        forward_read_count=100,
        reverse_read_count=0,
        paired=False,
        read_length_min=250,
        read_length_max=250,
    )

    result = evaluate_parameters(
        profile,
        forward_trim=230,
        reverse_trim=0,
        forward_max_expected_error=1.0,
        reverse_max_expected_error=0.0,
        minimum_overlap=20,
        forward_read_length=250,
    )

    assert result.reverse_trim == 0
    assert result.reverse_max_expected_error == 0.0
    assert result.merge_risk == "not_applicable"
    assert result.estimated_overlap is None
    assert result.quality_verdict in {"strong", "usable"}
    assert result.effective_retention <= result.estimated_retention
    assert abs(
        result.score
        - (result.retention_score_component + result.overlap_score_bonus - result.expected_error_penalty)
    ) < 1e-9
    assert result.warnings == []
