"""Benchmark helpers for comparing recommendation strategies."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from time import perf_counter
from typing import Any

from .models import AssayContext, DatasetProfile, EvaluationResult
from .qc import infer_profile
from .scoring import evaluate_parameters, make_stub_recommendations


def run_benchmark(
    input_path: str | Path,
    *,
    minimum_overlap: int,
    primers_already_trimmed: bool = False,
    assay: AssayContext | None = None,
    dada2_results_path: str | Path | None = None,
    ground_truth_path: str | Path | None = None,
    dada2_asvs_path: str | Path | None = None,
) -> dict[str, Any]:
    profile_start = perf_counter()
    profile = infer_profile(
        input_path,
        primers_already_trimmed=primers_already_trimmed,
    )
    profile.assay = assay
    profile_ms = (perf_counter() - profile_start) * 1000.0

    recommend_start = perf_counter()
    recommendations = make_stub_recommendations(profile, minimum_overlap=minimum_overlap)
    recommend_ms = (perf_counter() - recommend_start) * 1000.0

    winner = recommendations[0]
    baseline = _legacy_fixed_baseline(profile, minimum_overlap=minimum_overlap)
    dada2_payload = (
        _benchmark_against_dada2(
            recommendations=recommendations,
            baseline=baseline,
            dada2_results_path=dada2_results_path,
            ground_truth_path=ground_truth_path,
            dada2_asvs_path=dada2_asvs_path,
        )
        if dada2_results_path is not None
        else None
    )

    payload = {
        "dataset": str(Path(input_path)),
        "profile": profile.to_dict(),
        "timing_ms": {
            "profile": round(profile_ms, 3),
            "recommend": round(recommend_ms, 3),
            "total": round(profile_ms + recommend_ms, 3),
        },
        "winner": winner.to_dict(),
        "baseline": baseline.to_dict(),
        "score_delta_vs_baseline": round(winner.score - baseline.score, 3),
        "retention_delta_vs_baseline": round(
            winner.estimated_retention - baseline.estimated_retention,
            4,
        ),
        "overlap_delta_vs_baseline": (
            winner.estimated_overlap - baseline.estimated_overlap
            if baseline.estimated_overlap is not None
            else None
        ),
        "recommendations": [item.to_dict() for item in recommendations],
    }
    if dada2_payload is not None:
        payload["dada2_benchmark"] = dada2_payload
    return payload


def _legacy_fixed_baseline(
    profile: DatasetProfile,
    *,
    minimum_overlap: int,
) -> EvaluationResult:
    forward_read_length = profile.forward_summary.length_mode if profile.forward_summary is not None else None
    reverse_read_length = profile.reverse_summary.length_mode if profile.reverse_summary is not None else None

    if profile.paired:
        forward_trim = min(240, forward_read_length or 240)
        reverse_trim = min(190, reverse_read_length or 190)
        reverse_max_expected_error = 2.0
    else:
        forward_trim = min(250, forward_read_length or 250)
        reverse_trim = 0
        reverse_max_expected_error = 0.0

    return evaluate_parameters(
        profile,
        forward_trim=forward_trim,
        reverse_trim=reverse_trim,
        forward_max_expected_error=2.0,
        reverse_max_expected_error=reverse_max_expected_error,
        minimum_overlap=minimum_overlap,
        amplicon_length=profile.assay.amplicon_length if profile.assay is not None else None,
        forward_read_length=forward_read_length,
        reverse_read_length=reverse_read_length,
    )


def _benchmark_against_dada2(
    *,
    recommendations: list[Any],
    baseline: EvaluationResult,
    dada2_results_path: str | Path,
    ground_truth_path: str | Path | None = None,
    dada2_asvs_path: str | Path | None = None,
) -> dict[str, Any]:
    rows = _load_dada2_rows(dada2_results_path)
    asv_rows = _load_asv_rows(dada2_asvs_path) if dada2_asvs_path is not None else []
    ground_truth = (
        _load_ground_truth_sequences(ground_truth_path) if ground_truth_path is not None else set()
    )
    matched_recommendations = []
    best_observed = None
    observed_by_tool = _best_observed_by_tool(rows)
    best_truth_metrics = None

    for recommendation in recommendations:
        match = _match_dada2_row(
            rows,
            forward_trim=recommendation.forward_trim,
            reverse_trim=recommendation.reverse_trim,
            forward_max_ee=recommendation.forward_max_expected_error,
            reverse_max_ee=recommendation.reverse_max_expected_error,
        )
        if match is not None:
            observed_score = _observed_dada2_score(match)
            truth_metrics = (
                _truth_metrics_for_params(
                    asv_rows,
                    ground_truth,
                    forward_trim=recommendation.forward_trim,
                    reverse_trim=recommendation.reverse_trim,
                    forward_max_ee=recommendation.forward_max_expected_error,
                    reverse_max_ee=recommendation.reverse_max_expected_error,
                )
                if asv_rows and ground_truth
                else None
            )
            matched_recommendations.append(
                {
                    "mode": recommendation.mode,
                    "observed": match,
                    "observed_score": observed_score,
                    "truth_metrics": truth_metrics,
                }
            )
            if best_observed is None or observed_score > best_observed["observed_score"]:
                best_observed = matched_recommendations[-1]
            if truth_metrics is not None and (
                best_truth_metrics is None
                or truth_metrics["f1"] > best_truth_metrics["truth_metrics"]["f1"]
            ):
                best_truth_metrics = matched_recommendations[-1]

    baseline_match = _match_dada2_row(
        rows,
        forward_trim=baseline.forward_trim,
        reverse_trim=baseline.reverse_trim,
        forward_max_ee=baseline.forward_max_expected_error,
        reverse_max_ee=baseline.reverse_max_expected_error,
    )
    baseline_payload = None
    if baseline_match is not None:
        baseline_truth_metrics = (
            _truth_metrics_for_params(
                asv_rows,
                ground_truth,
                forward_trim=baseline.forward_trim,
                reverse_trim=baseline.reverse_trim,
                forward_max_ee=baseline.forward_max_expected_error,
                reverse_max_ee=baseline.reverse_max_expected_error,
            )
            if asv_rows and ground_truth
            else None
        )
        baseline_payload = {
            "observed": baseline_match,
            "observed_score": _observed_dada2_score(baseline_match),
            "truth_metrics": baseline_truth_metrics,
        }

    return {
        "source": str(Path(dada2_results_path)),
        "matched_recommendations": matched_recommendations,
        "best_observed_recommendation": best_observed,
        "best_truth_recommendation": best_truth_metrics,
        "baseline": baseline_payload,
        "best_observed_by_tool": observed_by_tool,
        "ground_truth": (
            {
                "source": str(Path(ground_truth_path)),
                "expected_asvs": len(ground_truth),
            }
            if ground_truth_path is not None and ground_truth
            else None
        ),
    }


def _load_dada2_rows(path: str | Path) -> list[dict[str, Any]]:
    file_path = Path(path)
    suffix = file_path.suffix.lower()
    if suffix == ".json":
        payload = json.loads(file_path.read_text(encoding="utf-8"))
        if isinstance(payload, dict):
            if "results" in payload and isinstance(payload["results"], list):
                return [dict(item) for item in payload["results"]]
            raise ValueError("JSON DADA2 results must contain a 'results' list.")
        if isinstance(payload, list):
            return [dict(item) for item in payload]
        raise ValueError("Unsupported JSON DADA2 payload.")

    delimiter = "\t" if suffix == ".tsv" else ","
    with file_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        return [dict(row) for row in reader]


def _load_asv_rows(path: str | Path | None) -> list[dict[str, Any]]:
    if path is None:
        return []
    return _load_tabular_or_json_rows(path)


def _load_ground_truth_sequences(path: str | Path | None) -> list[str]:
    if path is None:
        return []
    file_path = Path(path)
    if file_path.suffix.lower() in {".fa", ".fasta", ".fna"}:
        return _load_fasta_sequences(file_path)
    rows = _load_tabular_or_json_rows(path)
    sequences: list[str] = []
    for row in rows:
        sequence = (
            row.get("sequence")
            or row.get("asv")
            or row.get("seq")
            or row.get("expected_sequence")
        )
        if sequence:
            sequences.append(str(sequence).strip().upper())
    return sequences


def _load_fasta_sequences(path: Path) -> list[str]:
    sequences: list[str] = []
    chunks: list[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if chunks:
                    sequences.append("".join(chunks).upper())
                    chunks = []
                continue
            chunks.append(line)
    if chunks:
        sequences.append("".join(chunks).upper())
    return sequences


def _load_tabular_or_json_rows(path: str | Path) -> list[dict[str, Any]]:
    file_path = Path(path)
    suffix = file_path.suffix.lower()
    if suffix == ".json":
        payload = json.loads(file_path.read_text(encoding="utf-8"))
        if isinstance(payload, dict):
            if "results" in payload and isinstance(payload["results"], list):
                return [dict(item) for item in payload["results"]]
            if "rows" in payload and isinstance(payload["rows"], list):
                return [dict(item) for item in payload["rows"]]
            raise ValueError("JSON payload must contain a 'results' or 'rows' list.")
        if isinstance(payload, list):
            return [dict(item) for item in payload]
        raise ValueError("Unsupported JSON payload.")

    delimiter = "\t" if suffix == ".tsv" else ","
    with file_path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        return [dict(row) for row in reader]


def _match_dada2_row(
    rows: list[dict[str, Any]],
    *,
    forward_trim: int,
    reverse_trim: int,
    forward_max_ee: float,
    reverse_max_ee: float,
) -> dict[str, Any] | None:
    for row in rows:
        try:
            if (
                int(float(row["forward_trim"])) == forward_trim
                and int(float(row.get("reverse_trim", 0))) == reverse_trim
                and abs(float(row["forward_max_ee"]) - forward_max_ee) < 1e-6
                and abs(float(row.get("reverse_max_ee", 0.0)) - reverse_max_ee) < 1e-6
            ):
                return row
        except (KeyError, TypeError, ValueError):
            continue
    return None


def _truth_metrics_for_params(
    asv_rows: list[dict[str, Any]],
    ground_truth: list[str],
    *,
    forward_trim: int,
    reverse_trim: int,
    forward_max_ee: float,
    reverse_max_ee: float,
) -> dict[str, Any]:
    observed = sorted(
        {
        str(row.get("sequence", "")).strip().upper()
        for row in asv_rows
        if _row_matches_params(
            row,
            forward_trim=forward_trim,
            reverse_trim=reverse_trim,
            forward_max_ee=forward_max_ee,
            reverse_max_ee=reverse_max_ee,
        )
        and row.get("sequence")
        }
    )
    truth_sequences = list(dict.fromkeys(sequence.upper() for sequence in ground_truth))
    recovered_truth_indexes: set[int] = set()
    truth_match_counts = [0] * len(truth_sequences)
    observed_match_count = 0
    fp = 0
    for sequence in observed:
        matched = False
        for index, truth_sequence in enumerate(truth_sequences):
            if sequence == truth_sequence or sequence in truth_sequence:
                matched = True
                recovered_truth_indexes.add(index)
                truth_match_counts[index] += 1
        if matched:
            observed_match_count += 1
        else:
            fp += 1
    tp = len(recovered_truth_indexes)
    fn = len(truth_sequences) - tp
    precision = tp / max(tp + fp, 1)
    recall = tp / max(tp + fn, 1)
    f1 = (2 * precision * recall) / max(precision + recall, 1e-12)
    over_splitting = sum(max(0, count - 1) for count in truth_match_counts)
    return {
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "precision": round(precision, 4),
        "recall": round(recall, 4),
        "f1": round(f1, 4),
        "observed_asvs": len(observed),
        "expected_asvs": len(truth_sequences),
        "observed_true_asvs": observed_match_count,
        "over_splitting": over_splitting,
        "match_mode": "exact_or_subsequence",
    }


def _row_matches_params(
    row: dict[str, Any],
    *,
    forward_trim: int,
    reverse_trim: int,
    forward_max_ee: float,
    reverse_max_ee: float,
) -> bool:
    try:
        return (
            int(float(row["forward_trim"])) == forward_trim
            and int(float(row.get("reverse_trim", 0) or 0)) == reverse_trim
            and abs(float(row["forward_max_ee"]) - forward_max_ee) < 1e-6
            and abs(float(row.get("reverse_max_ee", 0.0) or 0.0) - reverse_max_ee) < 1e-6
        )
    except (KeyError, TypeError, ValueError):
        return False


def _observed_dada2_score(row: dict[str, Any]) -> float:
    input_reads = max(float(row.get("input_reads", 0) or 0), 1.0)
    nonchim_reads = float(row.get("nonchim_reads", 0) or 0)
    asvs = float(row.get("asvs", 0) or 0)
    nonchim_retention = nonchim_reads / input_reads
    return round((nonchim_retention * 100.0) + min(asvs, 50.0) * 0.2, 3)


def _best_observed_by_tool(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    by_tool: dict[str, dict[str, Any]] = {}
    for row in rows:
        tool = str(row.get("source_tool", "unknown"))
        observed_score = _observed_dada2_score(row)
        payload = {
            "source_tool": tool,
            "observed_score": observed_score,
            "forward_trim": int(float(row.get("forward_trim", 0) or 0)),
            "reverse_trim": int(float(row.get("reverse_trim", 0) or 0)),
            "forward_max_ee": float(row.get("forward_max_ee", 0) or 0),
            "reverse_max_ee": float(row.get("reverse_max_ee", 0) or 0),
            "nonchim_reads": float(row.get("nonchim_reads", 0) or 0),
            "asvs": float(row.get("asvs", 0) or 0),
        }
        current = by_tool.get(tool)
        if current is None or payload["observed_score"] > current["observed_score"]:
            by_tool[tool] = payload
    return sorted(by_tool.values(), key=lambda item: item["observed_score"], reverse=True)
