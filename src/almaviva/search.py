"""Bounded empirical search with Pareto filtering and an explicit robust policy.

No truth labels, platform bonuses, or historical candidate-family scores are used.
All metrics describe the estimator's sample, not biological accuracy.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
import itertools
import math

from .models import Recommendation


@dataclass(frozen=True)
class SearchConfig:
    trim_step: int = 25
    ee_grid: tuple[float, ...] = (0.05, 0.1, 0.5, 1.0, 2.0, 4.0)
    retention_tolerance: float = 0.02
    min_sample_retention: float = 0.0
    max_candidates: int = 10
    max_evaluations: int = 5000

    def __post_init__(self):
        if any(not isinstance(x, int) or x <= 0 for x in
               (self.trim_step, self.max_candidates, self.max_evaluations)):
            raise ValueError("Search step, output count and evaluation budget must be positive integers.")
        if (not self.ee_grid or any(not math.isfinite(x) or x < 0 for x in self.ee_grid)
                or len(set(self.ee_grid)) != len(self.ee_grid)):
            raise ValueError("EE grid must contain unique finite nonnegative thresholds.")
        if not 0 <= self.retention_tolerance <= 1 or not 0 <= self.min_sample_retention <= 1:
            raise ValueError("Retention tolerance and minimum must lie in [0, 1].")


def load_sample_map(path, file_pairs):
    """TSV file_pair, sample_id, role=sample|control; require exact full coverage."""
    mapping = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"file_pair", "sample_id", "role"}.issubset(reader.fieldnames or []):
            raise ValueError("Sample map requires file_pair, sample_id and role columns.")
        for row in reader:
            key, sample, role = row["file_pair"], row["sample_id"], row["role"]
            if key in mapping or not sample or role not in {"sample", "control"}:
                raise ValueError("Sample map requires unique file pairs, nonempty samples and valid roles.")
            mapping[key] = (sample, role)
    if set(mapping) != set(file_pairs):
        raise ValueError("Sample map must cover exactly the input file pairs.")
    for sample in {sample for sample, _ in mapping.values()}:
        if len({role for s, role in mapping.values() if s == sample}) != 1:
            raise ValueError("A sample cannot have both sample and control roles.")
    if not any(role == "sample" for _, role in mapping.values()):
        raise ValueError("At least one non-control sample is required.")
    return mapping


def summarize_samples(estimate, mapping):
    groups = {}
    for name, row in estimate["per_file_pair"].items():
        sample, role = mapping[name]
        if role == "control":
            continue
        group = groups.setdefault(sample, dict(sampled_pairs=0, retained_pairs=0,
                                               retained_expected_errors=0.0, retained_bases=0))
        for key in group:
            group[key] += row[key]
    for group in groups.values():
        group["fraction"] = group["retained_pairs"] / group["sampled_pairs"]
        group["error_per_base"] = (group["retained_expected_errors"] / group["retained_bases"]
                                   if group["retained_bases"] else None)
    fractions = [group["fraction"] for group in groups.values()]
    return {
        "samples": groups,
        "worst_sample_retention": min(fractions),
        "mean_sample_retention": math.fsum(fractions) / len(fractions),
        "mean_sample_error_per_base": (
            math.fsum(group["error_per_base"] for group in groups.values()) / len(groups)
            if all(group["error_per_base"] is not None for group in groups.values()) else None),
    }


def _dominates(a, b):
    # Positive means better for all objectives. Overlap is a constraint, not a bonus.
    av = (a["worst_sample_retention"], a["mean_sample_retention"], -a["mean_sample_error_per_base"])
    bv = (b["worst_sample_retention"], b["mean_sample_retention"], -b["mean_sample_error_per_base"])
    return all(x >= y for x, y in zip(av, bv)) and any(x > y for x, y in zip(av, bv))


def pareto_frontier(candidates):
    # Equal objective vectors cannot dominate one another. Compare unique vectors
    # once, then retain all tied parameterizations for deterministic tie-breaking.
    groups = {}
    for candidate in candidates:
        m = candidate["metrics"]
        key = m["worst_sample_retention"], m["mean_sample_retention"], m["mean_sample_error_per_base"]
        groups.setdefault(key, []).append(candidate)
    representatives = [group[0] for group in groups.values()]
    keep = {id(c) for c in representatives if not any(
        _dominates(other["metrics"], c["metrics"]) for other in representatives if other is not c)}
    allowed = {key for key, group in groups.items() if id(group[0]) in keep}
    return [c for c in candidates if (
        c["metrics"]["worst_sample_retention"], c["metrics"]["mean_sample_retention"],
        c["metrics"]["mean_sample_error_per_base"]) in allowed]


def policy_order(candidates, tolerance):
    """Protect worst sample, then mean within a tolerance band, then minimize error."""
    if not candidates:
        return []
    best_worst = max(c["metrics"]["worst_sample_retention"] for c in candidates)
    robust = [c for c in candidates if c["metrics"]["worst_sample_retention"] >= best_worst - tolerance]
    best_mean = max(c["metrics"]["mean_sample_retention"] for c in robust)
    shortlist = {c["params"] for c in robust
                 if c["metrics"]["mean_sample_retention"] >= best_mean - tolerance}
    return sorted(candidates, key=lambda c: (
        c["params"] not in shortlist,
        c["metrics"]["mean_sample_error_per_base"] if c["params"] in shortlist else -c["metrics"]["worst_sample_retention"],
        -c["metrics"]["mean_sample_retention"], -c["overlap"], c["params"],
    ))


def empirical_search(profile, estimator, *, minimum_overlap, config=None, sample_map=None):
    config = config or SearchConfig()
    if not profile.paired or not profile.primers_already_trimmed:
        raise ValueError("Empirical search requires paired, primer-trimmed inputs.")
    if profile.assay is None or profile.assay.overlap_length is None:
        raise ValueError("Empirical search requires an assay length in input FASTQ coordinates.")
    if not isinstance(minimum_overlap, int) or minimum_overlap <= 0:
        raise ValueError("Minimum overlap must be a positive integer.")
    if any(w.severity == "error" for w in profile.warnings):
        raise ValueError("Resolve input profile errors before empirical search.")
    mapping = (load_sample_map(sample_map, estimator.samples) if sample_map is not None
               else {name: (name, "sample") for name in estimator.samples})
    active = [pairs for name, pairs in estimator.samples.items() if mapping[name][1] == "sample"]
    max_f = max(len(f.cumulative_ee) - 1 for pairs in active for f, _ in pairs)
    max_r = max(len(r.cumulative_ee) - 1 for pairs in active for _, r in pairs)
    length = profile.assay.overlap_length
    required = length + minimum_overlap
    summary = {"method": "empirical_pareto_v1", "sample_unit": "mapped_sample" if sample_map else "file_pair",
               "sample_mapping": mapping, "retention_tolerance": config.retention_tolerance,
               "min_sample_retention": config.min_sample_retention, "trim_step": config.trim_step,
               "ee_grid": config.ee_grid, "evaluated_candidates": 0, "admissible_candidates": 0,
               "max_evaluations": config.max_evaluations, "max_candidates": config.max_candidates,
               "sampled_pairs_per_file": {name: len(pairs) for name, pairs in estimator.samples.items()},
               "frontier_candidates": 0, "returned_candidates": 0, "length_used_for_overlap": length,
               "sampling": estimator.sampling, "sampling_seed": estimator.seed,
               "score_definition": "negative ordinal policy rank; not biological confidence"}
    if max_f + max_r < required or min(max_f, max_r) < 20:
        summary["status"] = "no_geometrically_feasible_candidate"
        return [], summary

    def grid(low, high):
        return sorted(set(range(low, high + 1, config.trim_step)) | {high})

    f_grid = grid(max(20, required - max_r), max_f)
    r_grid = grid(max(20, required - max_f), max_r)
    trims = {(f, r) for f in f_grid for r in r_grid if f + r >= required}
    # Include the exact overlap boundary in each direction even between grid points.
    trims.update((f, required - f) for f in f_grid if 20 <= required - f <= max_r)
    trims.update((required - r, r) for r in r_grid if 20 <= required - r <= max_f)
    coarse = {(f, r, ef, er) for f, r in trims for ef, er in itertools.product(config.ee_grid, repeat=2)}
    if len(coarse) > config.max_evaluations:
        raise ValueError("Coarse grid exceeds search budget; increase --trim-step or reduce --ee-grid.")
    seen, candidates = set(), []

    def evaluate(keys):
        for key in sorted(keys - seen):
            seen.add(key)
            estimate = estimator.estimate(*key)
            metrics = summarize_samples(estimate, mapping)
            if metrics["worst_sample_retention"] <= 0 or metrics["worst_sample_retention"] < config.min_sample_retention:
                continue
            candidates.append({"params": key, "metrics": metrics, "estimate": estimate,
                               "overlap": key[0] + key[1] - length})

    evaluate(coarse)
    seeds, seen_trims = [], set()
    for candidate in policy_order(pareto_frontier(candidates), config.retention_tolerance):
        trims = candidate["params"][:2]
        if trims not in seen_trims:
            seeds.append(candidate)
            seen_trims.add(trims)
        if len(seeds) == 3:
            break
    summary["refinement_seeds"] = [seed["params"] for seed in seeds]
    fine = set()
    for seed in seeds:
        f, r, ef, er = seed["params"]
        for df, dr in itertools.product((-5, 0, 5), repeat=2):
            for scale_f, scale_r in itertools.product((0.8, 1.0, 1.2), repeat=2):
                if 20 <= f + df <= max_f and 20 <= r + dr <= max_r and f + df + r + dr >= required:
                    fine.add((f + df, r + dr, round(ef * scale_f, 8), round(er * scale_r, 8)))
    if len(seen | fine) <= config.max_evaluations:
        evaluate(fine)
        summary["refinement"] = "completed"
    else:
        summary["refinement"] = "skipped_budget"
    frontier = policy_order(pareto_frontier(candidates), config.retention_tolerance)
    summary.update(evaluated_candidates=len(seen), admissible_candidates=len(candidates),
                   frontier_candidates=len(frontier), returned_candidates=min(len(frontier), config.max_candidates),
                   status="selected" if frontier else "no_candidate_passes_all_sample_constraints")
    result = []
    for rank, candidate in enumerate(frontier[:config.max_candidates], 1):
        f, r, ef, er = candidate["params"]
        metrics = candidate["metrics"]
        result.append(Recommendation(
            mode=f"empirical_pareto_{rank}", forward_trim=f, reverse_trim=r,
            forward_max_expected_error=ef, reverse_max_expected_error=er,
            estimated_retention=metrics["mean_sample_retention"],
            effective_retention=metrics["mean_sample_retention"],
            estimated_overlap=candidate["overlap"], score=-float(rank),
            rationale="Pareto candidate ranked by worst-sample retention, mean retention and retained-base expected error.",
            overlap_margin=candidate["overlap"] - minimum_overlap,
            merge_risk="high" if candidate["overlap"] - minimum_overlap < 5 else "moderate" if candidate["overlap"] - minimum_overlap < 15 else "low",
            eligibility="eligible", score_components={"ordinal_policy_rank": -float(rank)},
            diagnostics={"search": summary, "robustness": metrics, "retention": candidate["estimate"],
                         "retention_aggregation": "unweighted mean across non-control samples",
                         "on_pareto_frontier": True},
        ))
    return result, summary
