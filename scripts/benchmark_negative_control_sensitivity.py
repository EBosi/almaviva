#!/usr/bin/env python3
"""Exploratory blank-based ASV removal on frozen mock outputs; no DADA2 rerun.

This is an enrichment sensitivity analysis, not decontam or a validated
contamination classifier. Masks are built without consulting mock truth.
"""
import argparse
import collections
import csv
import datetime
import hashlib
import itertools
import json
from pathlib import Path

from almaviva.truth import ExpectedFeature, ObservedFeature, canonical_sequence, evaluate_truth

ROOT = Path(__file__).resolve().parents[2] / "analyses/three_platform_mock"
TECHS = ("AVITI", "MiSeq", "NextSeq")
METHODS = ("almaviva", "figaro")
MOCKS = tuple(f"Mock{i}" for i in range(1, 6))
POLICIES = ("none", "any_blank_presence_diagnostic", "enrichment_10x",
            "enrichment_100x", "enrichment_1000x")


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path, rows):
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sequence_id(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


def enriched(sequence, observations, fold, minimum_blank_count=3):
    blank = observations["NegCtrl"]
    if blank[sequence] < minimum_blank_count:
        return False
    blank_fraction = blank[sequence] / sum(blank.values())
    maximum_mock_fraction = max(
        observations[s][sequence] / sum(observations[s].values()) for s in MOCKS)
    return blank_fraction >= fold * maximum_mock_fraction


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        default=ROOT / "comparison_v1/negative_control_sensitivity_v1")
    args = parser.parse_args()
    run = ROOT / "comparison_v1"
    closure = ROOT / "mock_comparison_closure.json"
    frozen = json.loads(closure.read_text())["sha256"]
    for path, sha in frozen.items():
        assert digest(ROOT / path) == sha, f"Frozen source changed: {path}"

    inputs = [closure, run / "summary/provisional_expected_features.tsv",
              run / "summary/per_sample_metrics.tsv",
              run / "abundance_sensitivity_v1/per_sample_metrics.tsv"]
    data = {}
    for tech, method in itertools.product(TECHS, METHODS):
        path = run / "dada2" / tech / method / "asvs_by_sample.tsv"
        inputs.append(path)
        observations = {s: collections.Counter() for s in (*MOCKS, "NegCtrl")}
        for row in read(path):
            count = int(row["abundance"])
            assert count > 0
            observations[row["sample"]][canonical_sequence(row["sequence"])] += count
        assert all(sum(observations[s].values()) > 0 for s in observations)
        data[tech, method] = observations

    # Same sequence mask for both recommenders within each technology. The two
    # outputs are alternative analyses, NOT independent negative-control replicates.
    # Enrichment requires agreement in both outputs and is checked against the
    # maximum relative abundance of any positive, separately in each output.
    masks = {}
    for tech in TECHS:
        universe = set().union(*(data[tech, m]["NegCtrl"] for m in METHODS))
        masks[tech, "none"] = set()
        masks[tech, "any_blank_presence_diagnostic"] = universe
        for fold in (10, 100, 1000):
            masks[tech, f"enrichment_{fold}x"] = {
                seq for seq in universe
                if all(enriched(seq, data[tech, m], fold) for m in METHODS)}

    # Only now read truth for annotation and scoring; expected sequences receive
    # no exemption from removal, and the truth denominator remains unchanged.
    expected = [ExpectedFeature(r["feature_id"], r["sequence"],
                                float(r["expected_abundance"]), r["taxonomy"])
                for r in read(run / "summary/provisional_expected_features.tsv")]
    taxa = collections.defaultdict(set)
    for feature in expected:
        taxa[canonical_sequence(feature.sequence)].add(feature.taxonomy)
    baseline = {(r["technology"], r["method"], r["sample"]): r
                for r in read(run / "summary/per_sample_metrics.tsv")}
    prior_filtered = {(r["technology"], r["method"], r["sample"]): r
                      for r in read(run / "abundance_sensitivity_v1/per_sample_metrics.tsv")
                      if r["policy"] == "minimum_fraction" and float(r["threshold"]) == .001}
    audit, mask_rows, metrics_rows, corrected = [], [], [], []
    for tech, method in itertools.product(TECHS, METHODS):
        obs = data[tech, method]
        blank_total = sum(obs["NegCtrl"].values())
        for seq in sorted(masks[tech, "any_blank_presence_diagnostic"]):
            count = obs["NegCtrl"][seq]
            maximum = max(obs[s][seq] / sum(obs[s].values()) for s in MOCKS)
            audit.append(dict(technology=tech, method=method, sequence_sha256=sequence_id(seq),
                sequence=seq, blank_count=count, blank_total=blank_total,
                blank_fraction=count / blank_total,
                mock_prevalence=sum(obs[s][seq] > 0 for s in MOCKS),
                mock_count_total=sum(obs[s][seq] for s in MOCKS),
                maximum_mock_fraction=maximum,
                enrichment_vs_maximum=(count / blank_total) / maximum if maximum else None,
                blank_only=maximum == 0,
                expected_taxa=";".join(sorted(taxa.get(seq, ()))),
                **{s: obs[s][seq] for s in MOCKS}))
        for sample, policy, fraction in itertools.product(MOCKS, POLICIES, (0., .001)):
            counts = obs[sample]
            total = sum(counts.values())
            mask = masks[tech, policy]
            decontaminated = {s: n for s, n in counts.items() if s not in mask}
            # Original nonchimeric denominator stays fixed for comparability.
            selected = {s: n for s, n in decontaminated.items() if n >= fraction * total}
            metrics, _ = evaluate_truth(expected, [ObservedFeature(s, n) for s, n in selected.items()])
            removed = total - sum(decontaminated.values())
            row = dict(technology=tech, method=method, sample=sample, policy=policy,
                       minimum_fraction=fraction, prefilter_pairs=total,
                       blank_removed_asvs=len(counts) - len(decontaminated),
                       blank_removed_pairs=removed,
                       blank_removed_fraction=removed / total,
                       blank_removed_expected_pairs=sum(n for s, n in counts.items() if s in mask and s in taxa),
                       postfilter_pairs=sum(selected.values()),
                       postfilter_fraction_of_common=sum(selected.values()) / int(baseline[tech, method, sample]["common_pairs"]),
                       **metrics)
            metrics_rows.append(row)
            if policy == "none":
                previous = prior_filtered if fraction else baseline
                for k in ("tp", "fp", "fn", "f1", "bray_curtis"):
                    assert abs(float(row[k]) - float(previous[tech, method, sample][k])) < 1e-12
            if policy == "enrichment_100x" and fraction == 0:
                for seq, count in sorted(selected.items()):
                    corrected.append(dict(technology=tech, method=method, sample=sample,
                                          sequence_sha256=sequence_id(seq), sequence=seq, abundance=count))
    for (tech, policy), mask in sorted(masks.items()):
        for seq in sorted(mask):
            mask_rows.append(dict(technology=tech, policy=policy, sequence_sha256=sequence_id(seq),
                                  sequence=seq, expected_taxa=";".join(sorted(taxa.get(seq, ()))),
                                  present_in_mocks=any(data[tech, m][s][seq] > 0 for m in METHODS for s in MOCKS)))
    means = []
    fields = ("f1", "precision", "recall", "bray_curtis", "blank_removed_asvs",
              "blank_removed_pairs", "blank_removed_fraction", "blank_removed_expected_pairs",
              "postfilter_pairs", "postfilter_fraction_of_common")
    for tech, method, policy, fraction in itertools.product(TECHS, METHODS, POLICIES, (0., .001)):
        subset = [r for r in metrics_rows if (r["technology"], r["method"], r["policy"], r["minimum_fraction"])
                  == (tech, method, policy, fraction)]
        assert len(subset) == 5
        means.append(dict(technology=tech, method=method, policy=policy, minimum_fraction=fraction,
                          **{f"mean_{k}": sum(r[k] for r in subset) / 5 for k in fields}))

    args.output.mkdir(parents=True, exist_ok=False)
    for filename, rows in (("blank_asv_audit.tsv", audit), ("removal_masks.tsv", mask_rows),
                           ("per_sample_metrics.tsv", metrics_rows), ("mean_metrics.tsv", means),
                           ("exploratory_corrected_asvs_100x.tsv", corrected)):
        write(args.output / filename, rows)
    provenance = dict(status="complete", created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        interpretation="Exploratory blank-enrichment sensitivity, not decontam or proven contaminant classification",
        mask_rule="For each technology, identical ASV mask for both recommenders; canonical exact sequences",
        enrichment_rule="At least 3 blank counts and blank fraction >= fold * maximum fraction across the five mocks, in BOTH method outputs; fold=10,100,1000; no truth consulted",
        diagnostic_rule="Any ASV detected in either method's blank; diagnostic over-removal scenario only",
        control_design="One water control per technology; library independence across technologies unknown; two method outputs are not control replicates",
        abundance_rule="0 or 0.001 inclusive, denominator original nonchimeric sample total before either filter; composition renormalized afterwards",
        corrected_table="100x representative exploratory result; full 10x/100x/1000x grid reported, no best-scoring cutoff chosen; only mock rows",
        truth_policy="No protection of expected ASVs; all expected features kept in evaluation denominator",
        limitations="No DNA concentrations available; low control depth; enrichment cannot establish reagent origin, spillover direction, or completeness of removal",
        frozen_snapshot_verified_files=len(frozen),
        source_sha256={str(p.relative_to(ROOT)): digest(p) for p in inputs},
        script_sha256=digest(Path(__file__)),
        truth_module_sha256=digest(Path(__file__).resolve().parents[1] / "src/almaviva/truth.py"),
        output_sha256={p.name: digest(p) for p in args.output.glob("*.tsv")})
    (args.output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    for row in means:
        if row["minimum_fraction"] == 0 and row["policy"] in ("none", "enrichment_100x", "any_blank_presence_diagnostic"):
            print(row["technology"], row["method"], row["policy"],
                  "F1", round(row["mean_f1"], 4), "recall", round(row["mean_recall"], 4),
                  "removed%", round(100 * row["mean_blank_removed_fraction"], 4))


if __name__ == "__main__":
    main()
