import pytest
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

from almaviva.truth import ExpectedFeature as E, ObservedFeature as O, evaluate_truth


def test_perfect_composition_and_unique_amplicon_counts():
    metrics, rows = evaluate_truth([E("a", "AAAA", 1), E("b", "CCCC", 3)],
                                   [O("AAAA", 10), O("CCCC", 30)])
    assert (metrics["tp"], metrics["fp"], metrics["fn"]) == (2, 0, 0)
    assert metrics["f1"] == metrics["bray_curtis_similarity"] == 1
    assert metrics["l1_fraction_distance"] == 0


def test_extra_mass_is_included_in_composition():
    metrics, rows = evaluate_truth([E("a", "AAAA", 1)], [O("AAAA", 50), O("CCCC", 50)])
    assert metrics["l1_fraction_distance"] == 1
    assert metrics["bray_curtis"] == 0.5
    assert sum(row["observed_fraction"] for row in rows) == 1
    assert metrics["fp"] == 1


def test_disjoint_composition_and_empty_output():
    truth = [E("a", "AAAA", 1)]
    disjoint, _ = evaluate_truth(truth, [O("CCCC", 1)])
    empty, _ = evaluate_truth(truth, [])
    assert disjoint["l1_fraction_distance"] == 2
    assert disjoint["bray_curtis"] == empty["bray_curtis"] == 1
    assert empty["observed_empty"]
    assert empty["pearson_expected_vs_observed"] is None
    assert empty["fn"] == 1


def test_identical_references_and_reverse_complements_collapse_without_order_dependence():
    truth = [E("a", "AAAA", 1), E("b", "TTTT", 2), E("c", "CCCC", 3)]
    observed = [O("AAAA", 1), O("TTTT", 2), O("CCCC", 3), O("ACAC", 0)]
    result = evaluate_truth(truth, observed)
    assert result == evaluate_truth(truth[::-1], observed[::-1])
    metrics, rows = result
    assert metrics["expected_asvs"] == metrics["observed_asvs"] == metrics["tp"] == 2
    assert rows[0]["feature_ids"] == ["a", "b"]
    assert metrics["bray_curtis"] == 0


def test_ambiguous_subsequence_is_not_assigned_arbitrarily():
    truth = [E("a", "AAAAC", 1), E("b", "AAAAG", 1)]
    observed = [O("AAAA", 1)]
    result = evaluate_truth(truth, observed, match_mode="exact_or_subsequence")
    assert result == evaluate_truth(truth[::-1], observed, match_mode="exact_or_subsequence")
    assert result[0]["ambiguous_observed_asvs"] == 1
    assert result[0]["tp"] == 0
    assert result[0]["fp"] == 1


def test_exact_match_takes_precedence_and_splitting_counts_distinct_observations():
    metrics, _ = evaluate_truth([E("a", "AAAAC", 1)], [O("AAAAC", 2), O("AAAA", 1)],
                                match_mode="exact_or_subsequence")
    assert metrics["over_splitting"] == 1
    assert metrics["observed_true_asvs"] == 2
    metrics, _ = evaluate_truth([E("a", "AAAA", 1), E("b", "AAAAC", 1)],
                                [O("AAAA", 1)], match_mode="exact_or_subsequence")
    assert metrics["ambiguous_observed_asvs"] == 0
    assert metrics["tp"] == 1


@pytest.mark.parametrize("value", [-1, float("nan"), float("inf")])
def test_invalid_abundances_are_rejected(value):
    with pytest.raises(ValueError):
        evaluate_truth([E("a", "AAAA", value)], [])
    with pytest.raises(ValueError):
        evaluate_truth([E("a", "AAAA", 1)], [O("AAAA", value)])


def test_duplicate_ids_and_empty_truth_are_rejected():
    with pytest.raises(ValueError):
        evaluate_truth([E("a", "AAAA", 1), E("a", "CCCC", 1)], [])
    with pytest.raises(ValueError):
        evaluate_truth([], [])


def test_metrics_script_writes_versioned_union_and_preserves_existing_output(tmp_path):
    expected = tmp_path / "truth.tsv"
    expected.write_text("feature_id\tsequence\texpected_abundance\na\tAAAA\t1\n")
    observed = tmp_path / "observed.tsv"
    observed.write_text("sequence\tabundance\nAAAA\t50\nCCCC\t50\n")
    repo = Path(__file__).resolve().parents[1]
    output = tmp_path / "metrics"
    command = [sys.executable, str(repo / "scripts/mock_truth_metrics.py"),
               "--expected-tsv", str(expected), "--dada2-asvs", str(observed),
               "--forward-trim", "20", "--reverse-trim", "20",
               "--forward-max-ee", "1", "--reverse-max-ee", "1", "--output-dir", str(output)]
    env = {**os.environ, "PYTHONPATH": str(repo / "src"), "MPLBACKEND": "Agg"}
    result = subprocess.run(command, env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    with (output / "truth_metrics.tsv").open() as handle:
        metrics = {row["metric"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}
    assert metrics["match_mode"] == "exact"
    assert float(metrics["bray_curtis"]) == 0.5
    provenance = json.loads((output / "metrics_provenance.json").read_text())
    assert provenance["metrics_version"] == "2.0"
    original = (output / "truth_metrics.tsv").read_bytes()
    retry = subprocess.run(command, env=env, capture_output=True, text=True)
    assert retry.returncode != 0
    assert (output / "truth_metrics.tsv").read_bytes() == original
