import json

import pytest

from almaviva.cli import main
from almaviva.models import AssayContext, DatasetProfile, selection_summary
from almaviva.retention import PairedRetentionEstimator, ReadFilterProfile
from almaviva.search import (SearchConfig, empirical_search, load_sample_map, pareto_frontier,
                             policy_order, summarize_samples)


def read(quality="I", length=30):
    return ReadFilterProfile.build("A" * length, quality * length, 33)


def estimator(samples=None):
    samples = samples or {"a_R?.fastq": [(read(), read())],
                          "b_R?.fastq": [(read("+"), read())]}
    return PairedRetentionEstimator(samples, sampling="head", seed=0, encoding="phred33",
                                    scanned_pairs={key: len(pairs) for key, pairs in samples.items()})


def profile(length=40):
    return DatasetProfile(sample_count=2, forward_read_count=2, reverse_read_count=2,
                          paired=True, primers_already_trimmed=True,
                          read_length_min=30, read_length_max=30,
                          assay=AssayContext(amplicon_length=length))


def candidate(key, worst, mean, error):
    return {"params": (key, 30, 1., 1.), "overlap": 20,
            "metrics": {"worst_sample_retention": worst, "mean_sample_retention": mean,
                        "mean_sample_error_per_base": error}}


def test_pareto_removes_dominated_candidates_but_retains_tradeoffs_and_ties():
    a = candidate(20, .8, .9, .01)
    dominated = candidate(21, .7, .8, .02)
    tradeoff = candidate(22, .7, .8, .001)
    tie = candidate(23, .8, .9, .01)
    frontier = pareto_frontier([a, dominated, tradeoff, tie])
    assert frontier == [a, tradeoff, tie]


def test_policy_protects_worst_sample_even_if_mean_is_better():
    balanced = candidate(20, .8, .8, .01)
    fragile = candidate(21, .6, .95, .001)
    assert policy_order([fragile, balanced], .02)[0] == balanced


def test_tolerance_allows_less_error_without_hidden_score_weights():
    high_retention = candidate(20, .9, .95, .01)
    cleaner = candidate(21, .89, .94, .001)
    assert policy_order([high_retention, cleaner], .02)[0] == cleaner
    assert policy_order([high_retention, cleaner], 0)[0] == high_retention
    assert policy_order([cleaner, high_retention], .02) == policy_order([high_retention, cleaner], .02)


def test_sample_summary_groups_lanes_and_excludes_controls(tmp_path):
    sample_map = tmp_path / "samples.tsv"
    sample_map.write_text("file_pair\tsample_id\trole\na\ts1\tsample\nb\ts1\tsample\nc\tntc\tcontrol\n")
    mapping = load_sample_map(sample_map, ["a", "b", "c"])
    estimates = {"per_file_pair": {
        "a": dict(sampled_pairs=10, retained_pairs=10, retained_expected_errors=2., retained_bases=100),
        "b": dict(sampled_pairs=10, retained_pairs=0, retained_expected_errors=0., retained_bases=0),
        "c": dict(sampled_pairs=100, retained_pairs=0, retained_expected_errors=0., retained_bases=0),
    }}
    metrics = summarize_samples(estimates, mapping)
    assert metrics["worst_sample_retention"] == metrics["mean_sample_retention"] == .5
    assert metrics["mean_sample_error_per_base"] == .02
    assert set(metrics["samples"]) == {"s1"}


@pytest.mark.parametrize("rows", ["a\ts1\tsample\n", "a\ts1\tsample\na\ts1\tsample\n",
                                   "a\ts1\tsample\nb\ts1\tcontrol\n",
                                   "a\ts1\tcontrol\nb\ts2\tcontrol\n"])
def test_invalid_or_incomplete_sample_map_is_rejected(tmp_path, rows):
    path = tmp_path / "samples.tsv"
    path.write_text("file_pair\tsample_id\trole\n" + rows)
    with pytest.raises(ValueError):
        load_sample_map(path, ["a", "b"])


def test_search_finds_asymmetric_thresholds_and_has_no_legacy_bonuses():
    candidates, summary = empirical_search(profile(), estimator(), minimum_overlap=10,
                                            config=SearchConfig(trim_step=10, ee_grid=(.01, 4.)))
    assert summary["status"] == "selected"
    assert summary["evaluated_candidates"] > 0
    assert selection_summary(candidates)["selected_mode"] == candidates[0].mode
    best = candidates[0]
    assert best.forward_max_expected_error > best.reverse_max_expected_error
    assert best.diagnostics["robustness"]["worst_sample_retention"] == 1
    assert set(best.score_components) == {"ordinal_policy_rank"}
    assert all(c.forward_trim + c.reverse_trim >= 50 for c in candidates)


def test_search_rejects_total_loss_of_one_sample_and_reports_empty_result():
    samples = {"a": [(read(), read())], "b": [(read("!"), read())]}
    candidates, summary = empirical_search(profile(), estimator(samples), minimum_overlap=10)
    assert candidates == []
    assert summary["status"] == "no_candidate_passes_all_sample_constraints"
    assert summary["admissible_candidates"] == 0


def test_impossible_geometry_and_budget_are_explicit():
    candidates, summary = empirical_search(profile(100), estimator(), minimum_overlap=10)
    assert not candidates
    assert summary["status"] == "no_geometrically_feasible_candidate"
    with pytest.raises(ValueError, match="budget"):
        empirical_search(profile(), estimator(), minimum_overlap=10,
                         config=SearchConfig(max_evaluations=1))


def test_cli_search_emits_policy_and_does_not_mutate_inputs(tmp_path, capsys):
    text = "@pair1\n" + "A" * 30 + "\n+\n" + "I" * 30 + "\n"
    for direction in (1, 2):
        (tmp_path / f"sample_R{direction}.fastq").write_text(text)
    main(["recommend", "-i", str(tmp_path), "--search-mode", "empirical-pareto",
          "--retention-model", "empirical", "--primers-already-trimmed",
          "--quality-encoding", "phred33", "-l", "40", "--minimum-overlap", "10",
          "--ee-grid", ".01", "1", "--no-plot-report", "--json"])
    result = json.loads(capsys.readouterr().out)
    assert result["search"]["method"] == "empirical_pareto_v1"
    assert result["selection"]["status"] == "selected"
    assert result["recommendations"][0]["score"] == -1
    assert (tmp_path / "sample_R1.fastq").read_text() == text


def test_cli_does_not_compare_policy_rank_with_legacy_score(tmp_path):
    with pytest.raises(ValueError, match="cannot be compared"):
        main(["recommend", "-i", str(tmp_path), "--search-mode", "empirical-pareto",
              "--retention-model", "empirical", "-l", "40", "--forward-trim", "30"])


def test_control_does_not_block_selection_when_explicitly_mapped(tmp_path):
    samples = {"mock": [(read(), read())], "ntc": [(read("!"), read())]}
    path = tmp_path / "samples.tsv"
    path.write_text("file_pair\tsample_id\trole\nmock\tmock1\tsample\nntc\tnegative\tcontrol\n")
    candidates, summary = empirical_search(profile(), estimator(samples), minimum_overlap=10, sample_map=path)
    assert summary["status"] == "selected"
    assert set(candidates[0].diagnostics["robustness"]["samples"]) == {"mock1"}
    assert "ntc" in candidates[0].diagnostics["retention"]["per_file_pair"]


def test_empty_search_result_can_generate_pdf(tmp_path, capsys):
    text = "@pair1\n" + "A" * 30 + "\n+\n" + "I" * 30 + "\n"
    for direction in (1, 2):
        (tmp_path / f"sample_R{direction}.fastq").write_text(text)
    pdf = tmp_path / "no_candidates.pdf"
    main(["recommend", "-i", str(tmp_path), "--search-mode", "empirical-pareto",
          "--retention-model", "empirical", "--primers-already-trimmed",
          "--quality-encoding", "phred33", "-l", "100", "--plot-report", str(pdf), "--json"])
    result = json.loads(capsys.readouterr().out)
    assert result["selection"]["status"] == "no_admissible_candidate"
    assert result["search"]["status"] == "no_geometrically_feasible_candidate"
    assert pdf.read_bytes().startswith(b"%PDF")
