"""Version 2 mock metrics on distinguishable, strand-invariant amplicons.

Exact matching is primary. Subsequence matching is diagnostic only; ambiguous
matches are rejected instead of assigned according to reference order.
Composition includes unmatched observed sequences on the union of supports.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import math

METRICS_VERSION = "2.0"
COMP = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


@dataclass(frozen=True)
class ExpectedFeature:
    feature_id: str
    sequence: str
    expected_abundance: float
    taxonomy: str = ""


@dataclass(frozen=True)
class ObservedFeature:
    sequence: str
    abundance: float


def canonical_sequence(sequence: str) -> str:
    sequence = sequence.upper()
    if not sequence or set(sequence) - set("ACGTRYKMSWBDHVN"):
        raise ValueError("Sequences must be nonempty IUPAC DNA strings.")
    return min(sequence, sequence.translate(COMP)[::-1])


def _abundance(value: float) -> None:
    if not math.isfinite(value) or value < 0:
        raise ValueError("Abundances must be finite and nonnegative.")


def normalize_features(expected, observed):
    """Collapse identical amplicons/RCs, retaining sorted source IDs as JSON-ready lists."""
    groups = defaultdict(list)
    seen_ids = set()
    for feature in expected:
        _abundance(feature.expected_abundance)
        sequence = canonical_sequence(feature.sequence)
        if not feature.feature_id or feature.feature_id in seen_ids:
            raise ValueError("Expected feature IDs must be nonempty and unique.")
        seen_ids.add(feature.feature_id)
        if feature.expected_abundance > 0:
            groups[sequence].append(feature)
    if not groups:
        raise ValueError("Truth must contain positive expected abundance.")
    truth = []
    for sequence, features in sorted(groups.items()):
        truth.append({
            "sequence": sequence,
            "feature_ids": sorted(f.feature_id for f in features),
            "taxonomy": "; ".join(sorted({f.taxonomy for f in features if f.taxonomy})),
            "abundance": math.fsum(f.expected_abundance for f in features),
        })
    counts = defaultdict(list)
    for feature in observed:
        _abundance(feature.abundance)
        sequence = canonical_sequence(feature.sequence)
        if feature.abundance > 0:
            counts[sequence].append(feature.abundance)
    observations = {s: math.fsum(values) for s, values in sorted(counts.items())}
    return truth, observations


def composition_metrics(rows):
    expected = [float(row["expected_fraction"]) for row in rows]
    observed = [float(row["observed_fraction"]) for row in rows]
    for value in expected + observed:
        _abundance(value)
    if not math.isclose(math.fsum(expected), 1.0, abs_tol=1e-9):
        raise ValueError("Expected fractions must sum to one.")
    observed_sum = math.fsum(observed)
    if not (observed_sum == 0 or math.isclose(observed_sum, 1.0, abs_tol=1e-9)):
        raise ValueError("Observed fractions must sum to one, or zero for an empty result.")
    deltas = [abs(e - o) for e, o in zip(expected, observed, strict=True)]
    l1 = math.fsum(deltas)
    bray = l1 / (math.fsum(expected) + observed_sum)
    mean_e = math.fsum(expected) / len(rows)
    mean_o = observed_sum / len(rows)
    numerator = math.fsum((e - mean_e) * (o - mean_o) for e, o in zip(expected, observed))
    denominator = math.sqrt(
        math.fsum((e - mean_e) ** 2 for e in expected)
        * math.fsum((o - mean_o) ** 2 for o in observed)
    )
    return {
        "l1_fraction_distance": l1,
        "mean_absolute_fraction_error": l1 / len(rows),
        "max_absolute_fraction_error": max(deltas),
        "bray_curtis": bray,
        "bray_curtis_similarity": 1.0 - bray,
        "pearson_expected_vs_observed": numerator / denominator if denominator else None,
        "observed_empty": observed_sum == 0,
    }


def evaluate_truth(expected, observed, *, match_mode="exact"):
    if match_mode not in {"exact", "exact_or_subsequence"}:
        raise ValueError("Unknown match mode.")
    truth, observations = normalize_features(expected, observed)
    by_sequence = {item["sequence"]: i for i, item in enumerate(truth)}
    assignments = defaultdict(list)
    extras = []
    ambiguous = 0
    for sequence, abundance in observations.items():
        matches = [by_sequence[sequence]] if sequence in by_sequence else []
        if not matches and match_mode == "exact_or_subsequence":
            rc = sequence.translate(COMP)[::-1]
            matches = [i for i, item in enumerate(truth) if any(
                seq in item["sequence"] or item["sequence"] in seq for seq in (sequence, rc)
            )]
        if len(matches) == 1:
            assignments[matches[0]].append((sequence, abundance))
        else:
            ambiguous += len(matches) > 1
            extras.append((sequence, abundance, "ambiguous" if matches else "unmatched"))

    tp, fp = len(assignments), len(extras)
    fn = len(truth) - tp
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / len(truth)
    matched_asvs = sum(len(items) for items in assignments.values())
    total_e = math.fsum(item["abundance"] for item in truth)
    total_o = math.fsum(observations.values())
    rows = []
    for i, item in enumerate(truth):
        rows.append({
            "feature_id": f"expected_{i + 1}", "feature_ids": item["feature_ids"],
            "sequence": item["sequence"], "taxonomy": item["taxonomy"], "kind": "expected",
            "expected_fraction": item["abundance"] / total_e,
            "observed_fraction": math.fsum(a for _, a in assignments[i]) / total_o if total_o else 0.0,
        })
    for i, (sequence, abundance, kind) in enumerate(extras):
        rows.append({
            "feature_id": f"extra_{i + 1}", "feature_ids": [], "sequence": sequence,
            "taxonomy": "", "kind": kind, "expected_fraction": 0.0,
            "observed_fraction": abundance / total_o,
        })
    metrics = {
        "metrics_version": METRICS_VERSION, "match_mode": match_mode,
        "composition_scope": "union_expected_and_observed", "tp": tp, "fp": fp, "fn": fn,
        "precision": precision, "recall": recall,
        "f1": 2 * precision * recall / (precision + recall) if precision + recall else 0.0,
        "observed_asvs": len(observations), "expected_asvs": len(truth),
        "expected_reference_rows": len(expected), "observed_true_asvs": matched_asvs,
        "over_splitting": matched_asvs - tp, "ambiguous_observed_asvs": ambiguous,
        **composition_metrics(rows),
    }
    return metrics, rows
