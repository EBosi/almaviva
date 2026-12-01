from pathlib import Path

from almaviva.cli import _append_assay_context_warnings
from almaviva.models import AssayContext, DatasetProfile, ReadSummary
from almaviva.qc import infer_profile
from almaviva.quality_profiles import bin_phred33_quality_string, bin_phred33_qscore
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
    ) > 0.05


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


def test_fragile_standard_profiles_clip_reverse_more_aggressively() -> None:
    profile = _profile_with_summaries(
        forward_curve=[33.0] * 220 + [24.0] * 31,
        reverse_curve=[29.0] * 150 + [14.0] * 20 + [10.0] * 81,
        amplicon_length=252,
    )
    recommendations = make_stub_recommendations(profile, minimum_overlap=20)
    by_mode = {item.mode: item for item in recommendations}

    assert by_mode["balanced"].reverse_trim <= 160
    assert by_mode["strict_quality"].reverse_trim <= 120


def test_fragile_standard_profiles_add_figaro_like_candidate() -> None:
    profile = _profile_with_summaries(
        forward_curve=[33.0] * 220 + [24.0] * 31,
        reverse_curve=[34.0] * 120 + [14.0] * 20 + [8.0] * 161,
        amplicon_length=252,
    )
    profile.quality_profile_type = "illumina_standard"
    recommendations = {item.mode: item for item in make_stub_recommendations(profile, minimum_overlap=20)}

    assert "figaro_like" in recommendations
    assert "figaro_core" in recommendations
    assert recommendations["figaro_like"].forward_trim < recommendations["balanced"].forward_trim
    assert recommendations["figaro_like"].reverse_trim < recommendations["balanced"].reverse_trim
    assert recommendations["figaro_like"].forward_max_expected_error == 2.0
    assert recommendations["figaro_like"].reverse_max_expected_error == 2.0
    assert recommendations["figaro_core"].forward_trim < recommendations["figaro_like"].forward_trim


def test_mock20_profile_prefers_figaro_like_candidate() -> None:
    data_dir = (Path(__file__).resolve().parents[1] / "benchmark_runs/mock-20/figaro_input")
    profile = infer_profile(data_dir)
    profile.assay = AssayContext(
        forward_primer="CCGTGCCAGCMGCCGCGGTAA",
        reverse_primer="GGACTACHVGGGTWTCTAAT",
        amplicon_length=252,
        marker_type="16S",
    )

    recommendations = make_stub_recommendations(profile, minimum_overlap=20)

    assert recommendations[0].mode in {"figaro_core", "search_figaro_core"}


def test_mock21_profile_prefers_figaro_core_candidate() -> None:
    data_dir = (Path(__file__).resolve().parents[1] / "benchmark_runs/mock-21/normalized")
    profile = infer_profile(data_dir)
    profile.assay = AssayContext(
        forward_primer="CCGTGCCAGCMGCCGCGGTAA",
        reverse_primer="GGACTACHVGGGTWTCTAAT",
        amplicon_length=252,
        marker_type="16S",
    )

    recommendations = make_stub_recommendations(profile, minimum_overlap=20)

    assert recommendations[0].mode in {"figaro_core", "search_figaro_core"}


def test_mock15_profile_with_assay_avoids_critical_overlap_candidate() -> None:
    data_dir = (Path(__file__).resolve().parents[1] / "benchmark_runs/mock-15/normalized")
    profile = infer_profile(data_dir)
    profile.assay = AssayContext(
        forward_primer="GTGCCAGCMGCCGCGGTAA",
        reverse_primer="GGACTACHVGGGTWTCTAAT",
        amplicon_length=252,
        marker_type="16S",
    )

    recommendations = make_stub_recommendations(profile, minimum_overlap=20)

    assert recommendations[0].merge_risk != "critical"
    assert recommendations[0].mode in {"figaro_overlap", "figaro_overlap_refined", "search_figaro_overlap"}


def test_standard_profiles_with_moderate_reverse_decay_add_figaro_standard_candidate() -> None:
    profile = _profile_with_summaries(
        forward_curve=[34.0] * 250 + [30.0] * 20 + [27.0] * 31,
        reverse_curve=[33.0] * 220 + [28.0] * 25 + [24.0] * 56,
        amplicon_length=427,
    )
    profile.quality_profile_type = "illumina_standard"
    recommendations = {item.mode: item for item in make_stub_recommendations(profile, minimum_overlap=20)}

    assert "figaro_standard" in recommendations
    assert "figaro_refined" in recommendations
    assert recommendations["figaro_standard"].forward_trim < recommendations["strict_quality"].forward_trim
    assert recommendations["figaro_standard"].reverse_trim < recommendations["strict_quality"].reverse_trim
    assert recommendations["figaro_standard"].forward_max_expected_error == 2.0
    assert recommendations["figaro_standard"].reverse_max_expected_error == 2.0
    assert abs(recommendations["figaro_refined"].forward_trim - recommendations["figaro_standard"].forward_trim) <= 5
    assert abs(recommendations["figaro_refined"].reverse_trim - recommendations["figaro_standard"].reverse_trim) <= 5
    assert recommendations["figaro_refined"].forward_max_expected_error <= recommendations["figaro_standard"].forward_max_expected_error
    assert recommendations["figaro_refined"].reverse_max_expected_error <= recommendations["figaro_standard"].reverse_max_expected_error


def test_stevens_profile_surfaces_figaro_standard_candidate() -> None:
    data_dir = (Path(__file__).resolve().parents[1] / "benchmark_runs/stevens_mock/SRR20752610")
    profile = infer_profile(data_dir)
    profile.assay = AssayContext(
        forward_primer="CCTACGGGNGGCWGCAG",
        reverse_primer="GACTACHVGGGTATCTAATCC",
        amplicon_length=427,
        marker_type="16S",
    )

    recommendations = {item.mode: item for item in make_stub_recommendations(profile, minimum_overlap=20)}

    assert "figaro_standard" in recommendations
    assert "figaro_refined" in recommendations
    assert recommendations["figaro_standard"].forward_trim == 237
    assert recommendations["figaro_standard"].reverse_trim == 245
    assert recommendations["figaro_standard"].forward_max_expected_error == 2.0
    assert recommendations["figaro_standard"].reverse_max_expected_error == 2.0
    assert abs(recommendations["figaro_refined"].forward_trim - 237) <= 5
    assert abs(recommendations["figaro_refined"].reverse_trim - 245) <= 5
    assert recommendations["figaro_refined"].forward_max_expected_error <= 1.8
    assert recommendations["figaro_refined"].reverse_max_expected_error <= 1.6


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


def test_short_amplicons_cap_overlap_bonus_when_overlap_is_abundant() -> None:
    profile = DatasetProfile(
        sample_count=1,
        forward_read_count=100,
        reverse_read_count=100,
        paired=True,
        read_length_min=250,
        read_length_max=250,
    )

    short_amplicon = evaluate_parameters(
        profile,
        forward_trim=230,
        reverse_trim=210,
        forward_max_expected_error=1.5,
        reverse_max_expected_error=1.5,
        minimum_overlap=20,
        amplicon_length=180,
        forward_read_length=250,
        reverse_read_length=250,
    )
    shorter_amplicon = evaluate_parameters(
        profile,
        forward_trim=230,
        reverse_trim=210,
        forward_max_expected_error=1.5,
        reverse_max_expected_error=1.5,
        minimum_overlap=20,
        amplicon_length=120,
        forward_read_length=250,
        reverse_read_length=250,
    )

    assert shorter_amplicon.estimated_overlap > short_amplicon.estimated_overlap
    assert short_amplicon.overlap_score_bonus == 3.0
    assert shorter_amplicon.overlap_score_bonus == 3.0


def test_short_amplicon_ranking_prefers_quality_over_excess_overlap() -> None:
    profile = _profile_with_summaries(
        forward_curve=[36.0] * 230 + [31.0] * 40 + [24.0] * 31,
        reverse_curve=[34.0] * 190 + [27.0] * 30 + [17.0] * 81,
        amplicon_length=180,
    )

    recommendations = make_stub_recommendations(profile, minimum_overlap=20)
    by_mode = {item.mode: item for item in recommendations}

    assert by_mode["strict_quality"].score > by_mode["high_retention"].score
    assert by_mode["strict_quality"].overlap_score_bonus <= by_mode["balanced"].overlap_score_bonus
    assert by_mode["balanced"].overlap_score_bonus <= 5.0


def test_binned_quality_profile_uses_less_aggressive_trim_and_max_ee() -> None:
    standard = _profile_with_summaries(
        forward_curve=[35.0] * 220 + [28.0] * 20 + [20.0] * 61,
        reverse_curve=[33.0] * 180 + [25.0] * 20 + [16.0] * 101,
    )
    binned = _profile_with_summaries(
        forward_curve=[35.0] * 220 + [28.0] * 20 + [20.0] * 61,
        reverse_curve=[33.0] * 180 + [25.0] * 20 + [16.0] * 101,
    )
    standard.quality_profile_type = "illumina_standard"
    binned.quality_profile_type = "illumina_binned"

    standard_recs = {item.mode: item for item in make_stub_recommendations(standard, minimum_overlap=20)}
    binned_recs = {item.mode: item for item in make_stub_recommendations(binned, minimum_overlap=20)}

    assert binned_recs["balanced"].forward_trim >= standard_recs["balanced"].forward_trim
    assert binned_recs["balanced"].reverse_trim >= standard_recs["balanced"].reverse_trim
    assert (
        binned_recs["balanced"].forward_max_expected_error
        >= standard_recs["balanced"].forward_max_expected_error
    )


def test_binned_quality_mapping_is_coarse_but_preserves_order() -> None:
    assert bin_phred33_qscore(5) == 2
    assert bin_phred33_qscore(15) == 12
    assert bin_phred33_qscore(25) == 23
    assert bin_phred33_qscore(35) == 37
    assert bin_phred33_quality_string("!5?I") == "#8FF"


def test_aviti_profile_prefers_tighter_expected_error_thresholds() -> None:
    standard = _profile_with_summaries(
        forward_curve=[36.0] * 250 + [32.0] * 30 + [28.0] * 21,
        reverse_curve=[35.0] * 200 + [30.0] * 35 + [24.0] * 66,
    )
    aviti = _profile_with_summaries(
        forward_curve=[36.0] * 250 + [32.0] * 30 + [28.0] * 21,
        reverse_curve=[35.0] * 200 + [30.0] * 35 + [24.0] * 66,
    )
    standard.quality_profile_type = "illumina_standard"
    aviti.quality_profile_type = "aviti"

    standard_recs = {item.mode: item for item in make_stub_recommendations(standard, minimum_overlap=20)}
    aviti_recs = {item.mode: item for item in make_stub_recommendations(aviti, minimum_overlap=20)}

    assert (
        aviti_recs["strict_quality"].forward_max_expected_error
        <= standard_recs["strict_quality"].forward_max_expected_error
    )
    assert (
        aviti_recs["balanced"].reverse_max_expected_error
        <= standard_recs["balanced"].reverse_max_expected_error
    )


def test_high_quality_ribosomal_profiles_use_tighter_max_ee_thresholds() -> None:
    profile = _profile_with_summaries(
        forward_curve=[36.0] * 301,
        reverse_curve=[35.0] * 301,
        amplicon_length=420,
    )
    profile.quality_profile_type = "illumina_standard"
    profile.assay = AssayContext(marker_type="16S", amplicon_length=420)

    recs = {item.mode: item for item in make_stub_recommendations(profile, minimum_overlap=20)}

    assert recs["strict_quality"].forward_max_expected_error <= 0.8
    assert recs["strict_quality"].reverse_max_expected_error <= 0.8
    assert recs["balanced"].forward_max_expected_error <= 1.4
    assert recs["balanced"].reverse_max_expected_error <= 1.4


def test_symmetric_high_quality_ribosomal_profiles_enter_ultra_strict_mode() -> None:
    curve = [35.0] * 301
    profile = _profile_with_summaries(
        forward_curve=curve,
        reverse_curve=curve,
        amplicon_length=420,
    )
    profile.quality_profile_type = "illumina_standard"
    profile.assay = AssayContext(marker_type="16S", amplicon_length=420)

    recs = {item.mode: item for item in make_stub_recommendations(profile, minimum_overlap=20)}

    assert recs["strict_quality"].forward_max_expected_error <= 0.1
    assert recs["strict_quality"].reverse_max_expected_error <= 0.1
    assert recs["balanced"].forward_max_expected_error <= 0.2
    assert recs["balanced"].reverse_max_expected_error <= 0.2


def test_fragile_profiles_keep_high_retention_competitive_without_forcing_it_to_win() -> None:
    profile = _profile_with_summaries(
        forward_curve=[34.0] * 170 + [24.0] * 40 + [17.0] * 91,
        reverse_curve=[31.0] * 130 + [20.0] * 30 + [14.0] * 141,
        amplicon_length=420,
    )
    profile.quality_profile_type = "illumina_standard"
    profile.assay = AssayContext(marker_type="16S", amplicon_length=420)

    recs = {item.mode: item for item in make_stub_recommendations(profile, minimum_overlap=20)}

    winner = max(recs.values(), key=lambda item: item.score)
    assert winner.mode != "high_retention"
    assert recs["strict_quality"].score > recs["high_retention"].score


def test_binned_ribosomal_profiles_do_not_use_the_high_confidence_tightening() -> None:
    standard = _profile_with_summaries(
        forward_curve=[36.0] * 301,
        reverse_curve=[35.0] * 301,
        amplicon_length=420,
    )
    binned = _profile_with_summaries(
        forward_curve=[36.0] * 301,
        reverse_curve=[35.0] * 301,
        amplicon_length=420,
    )
    standard.quality_profile_type = "illumina_standard"
    binned.quality_profile_type = "illumina_binned"
    standard.assay = AssayContext(marker_type="18S", amplicon_length=420)
    binned.assay = AssayContext(marker_type="18S", amplicon_length=420)

    standard_recs = {item.mode: item for item in make_stub_recommendations(standard, minimum_overlap=20)}
    binned_recs = {item.mode: item for item in make_stub_recommendations(binned, minimum_overlap=20)}

    assert binned_recs["strict_quality"].forward_max_expected_error >= standard_recs["strict_quality"].forward_max_expected_error
    assert binned_recs["balanced"].forward_max_expected_error >= standard_recs["balanced"].forward_max_expected_error


def test_high_confidence_profiles_use_composition_aware_error_target() -> None:
    profile = _profile_with_summaries(
        forward_curve=[35.0] * 301,
        reverse_curve=[35.0] * 301,
        amplicon_length=420,
    )
    profile.quality_profile_type = "illumina_standard"
    profile.assay = AssayContext(marker_type="16S", amplicon_length=420)

    near_target = evaluate_parameters(
        profile,
        forward_trim=272,
        reverse_trim=272,
        forward_max_expected_error=0.1,
        reverse_max_expected_error=0.1,
        minimum_overlap=20,
        amplicon_length=420,
        forward_read_length=301,
        reverse_read_length=301,
    )
    too_strict = evaluate_parameters(
        profile,
        forward_trim=272,
        reverse_trim=272,
        forward_max_expected_error=0.04,
        reverse_max_expected_error=0.04,
        minimum_overlap=20,
        amplicon_length=420,
        forward_read_length=301,
        reverse_read_length=301,
    )

    assert near_target.score > too_strict.score


def test_fragile_profiles_surface_figaro_family_first() -> None:
    profile = infer_profile((Path(__file__).resolve().parents[1] / "benchmark_runs/mock-21/input"))
    profile.assay = AssayContext(
        marker_type="16S",
        amplicon_length=252,
        forward_primer="CCGTGCCAGCMGCCGCGGTAA",
        reverse_primer="GGACTACHVGGGTWTCTAAT",
    )

    recommendations = make_stub_recommendations(profile, minimum_overlap=20)

    assert recommendations[0].mode in {"figaro_like", "figaro_core", "search_figaro_like", "search_figaro_core"}


def test_paired_profile_without_assay_gets_explicit_warning() -> None:
    profile = _profile_with_summaries(
        forward_curve=[35.0] * 251,
        reverse_curve=[33.0] * 251,
        amplicon_length=252,
    )
    profile.assay = None

    _append_assay_context_warnings(profile)

    assert any(item.code == "missing_assay_context" for item in profile.warnings)
