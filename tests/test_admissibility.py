import json

import pytest

from almaviva.cli import main
from almaviva.models import AssayContext, DatasetProfile, selection_summary
from almaviva.scoring import evaluate_parameters, make_stub_recommendations


def profile(length=None):
    return DatasetProfile(sample_count=1, forward_read_count=1, reverse_read_count=1,
                          paired=True, read_length_min=150, read_length_max=150,
                          assay=AssayContext(amplicon_length=length))


def evaluate(**overrides):
    kwargs = dict(forward_trim=150, reverse_trim=150, forward_max_expected_error=1,
                  reverse_max_expected_error=1, minimum_overlap=20,
                  amplicon_length=250, forward_read_length=150, reverse_read_length=150)
    kwargs.update(overrides)
    return evaluate_parameters(profile(), **kwargs)


@pytest.mark.parametrize("overrides", [
    {"forward_trim": 0}, {"reverse_trim": -1}, {"forward_trim": 12.5},
    {"minimum_overlap": 0}, {"amplicon_length": -1},
    {"forward_max_expected_error": float("nan")},
    {"reverse_max_expected_error": float("inf")},
    {"forward_max_expected_error": -1},
])
def test_invalid_parameters_are_rejected(overrides):
    with pytest.raises(ValueError):
        evaluate(**overrides)


def test_excessive_trim_is_unsafe_even_without_amplicon_length():
    result = evaluate(forward_trim=151, amplicon_length=None)
    assert result.eligibility == "ineligible"
    assert result.quality_verdict == "unsafe"
    assert "forward_trim_exceeds_observed_length" in result.exclusion_reasons


def test_unknown_overlap_remains_missing_and_cannot_select_winner():
    candidates = make_stub_recommendations(profile(), minimum_overlap=20)
    assert all(item.estimated_overlap is None and item.overlap_margin is None for item in candidates)
    assert selection_summary(candidates)["selected_mode"] is None
    assert selection_summary(candidates)["status"] == "unverified"
    assert evaluate(amplicon_length=None).quality_verdict == "unverified"


def test_impossible_overlap_never_selects_a_winner():
    candidates = make_stub_recommendations(profile(400), minimum_overlap=20)
    assert all(item.eligibility == "ineligible" for item in candidates)
    assert selection_summary(candidates)["status"] == "no_admissible_candidate"
    assert selection_summary(candidates)["selected_mode"] is None


def test_upper_amplicon_length_is_used_conservatively():
    data = profile(220)
    data.assay = AssayContext(amplicon_length=220, amplicon_length_max=300)
    candidates = make_stub_recommendations(data, minimum_overlap=20)
    assert all(c.estimated_overlap == c.forward_trim + c.reverse_trim - 300 for c in candidates)
    assert selection_summary(candidates)["selected_mode"] is None


def test_complete_score_components_reconstruct_scores():
    result = evaluate()
    assert sum(result.score_components.values()) == pytest.approx(result.score)
    for candidate in make_stub_recommendations(profile(220), minimum_overlap=20):
        assert sum(candidate.score_components.values()) == pytest.approx(candidate.score)
        assert "candidate_family" in candidate.score_components


def write_reads(path):
    for direction in (1, 2):
        (path / f"sample_R{direction}.fastq").write_text("@pair1\n" + "A" * 150 + "\n+\n" + "I" * 150 + "\n")


def test_cli_primer_coordinates_and_maximum_are_converted_once(tmp_path, capsys):
    write_reads(tmp_path)
    main(["recommend", "-i", str(tmp_path), "--primers-already-trimmed",
          "-a", "A" * 20, "-A", "C" * 20, "-l", "260", "--amplicon-length-max", "280",
          "--amplicon-length-basis", "primer-inclusive", "--no-plot-report", "--json",
          "--forward-trim", "150", "--reverse-trim", "150", "--forward-max-ee", "1", "--reverse-max-ee", "1"])
    output = json.loads(capsys.readouterr().out)
    assert output["profile"]["assay"]["amplicon_length"] == 220
    assert output["profile"]["assay"]["amplicon_length_max"] == 240
    assert output["evaluation"]["estimated_overlap"] == 60
    assert output["selection"]["status"] == "selected"
    assert all(c["estimated_overlap"] == c["forward_trim"] + c["reverse_trim"] - 240
               for c in output["recommendations"])


def test_cli_preserves_marker_without_primers(tmp_path, capsys):
    write_reads(tmp_path)
    main(["diagnose", "-i", str(tmp_path), "--marker-type", "18S", "--json"])
    assert json.loads(capsys.readouterr().out)["profile"]["assay"]["marker_type"] == "18S"


def test_cli_does_not_ignore_lone_maxee(tmp_path):
    write_reads(tmp_path)
    with pytest.raises(ValueError, match="forward-trim"):
        main(["recommend", "-i", str(tmp_path), "--forward-max-ee", "2", "--no-plot-report"])


def test_cli_requires_primers_for_length_conversion(tmp_path):
    with pytest.raises(ValueError, match="both primers"):
        main(["recommend", "-i", str(tmp_path), "--primers-already-trimmed", "-l", "300",
              "--amplicon-length-basis", "primer-inclusive"])


def test_invalid_length_range_is_rejected():
    with pytest.raises(ValueError):
        AssayContext(amplicon_length=300, amplicon_length_max=250)


def test_zero_empirical_retention_never_selects_a_winner(tmp_path, capsys):
    for direction in (1, 2):
        (tmp_path / f"sample_R{direction}.fastq").write_text("@pair1\n" + "N" * 150 + "\n+\n" + "I" * 150 + "\n")
    main(["recommend", "-i", str(tmp_path), "--retention-model", "empirical",
          "--quality-encoding", "phred33", "--primers-already-trimmed", "-l", "220",
          "--no-plot-report", "--json"])
    result = json.loads(capsys.readouterr().out)
    assert result["selection"]["status"] == "no_admissible_candidate"
    assert all("no_sampled_pairs_pass_filter" in c["exclusion_reasons"] for c in result["recommendations"])
