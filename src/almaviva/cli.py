"""Command line interface for Almaviva."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .benchmark import run_benchmark
from .config import DEFAULT_MINIMUM_OVERLAP
from .models import AssayContext
from .qc import infer_profile
from .reporting import (
    render_benchmark_text,
    render_diagnose_text,
    render_evaluation_text,
    render_json,
    render_recommend_text,
)
from .scoring import evaluate_parameters, make_stub_recommendations


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="almaviva",
        description="Explainable trim recommendations for amplicon sequencing workflows.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    diagnose = subparsers.add_parser(
        "diagnose",
        help="Inspect a dataset and report structural warnings before recommendation.",
    )
    _add_shared_input_arguments(diagnose)

    recommend = subparsers.add_parser(
        "recommend",
        help="Generate deterministic starter trim recommendations.",
    )
    _add_shared_input_arguments(recommend)
    _add_recommend_arguments(recommend)

    benchmark = subparsers.add_parser(
        "benchmark",
        help="Benchmark Almaviva against a fixed legacy baseline.",
    )
    _add_shared_input_arguments(benchmark)
    _add_benchmark_arguments(benchmark)

    for command_parser in (diagnose, recommend, benchmark):
        _add_assay_arguments(command_parser)
    return parser


def _add_shared_input_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "-i",
        "--input",
        type=Path,
        required=True,
        help="Directory containing FASTQ files.",
    )
    parser.add_argument(
        "--primers-already-trimmed",
        action="store_true",
        help="Flag datasets where primers have already been removed.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit machine-readable JSON output.",
    )


def _add_recommend_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--minimum-overlap",
        type=int,
        default=DEFAULT_MINIMUM_OVERLAP,
        help="Minimum desired overlap for paired-end reads.",
    )
    parser.add_argument(
        "--forward-trim",
        type=int,
        help="Evaluate a specific forward truncation length.",
    )
    parser.add_argument(
        "--reverse-trim",
        type=int,
        help="Evaluate a specific reverse truncation length.",
    )
    parser.add_argument(
        "--forward-max-ee",
        type=float,
        help="Evaluate a specific forward max expected error threshold.",
    )
    parser.add_argument(
        "--reverse-max-ee",
        type=float,
        help="Evaluate a specific reverse max expected error threshold.",
    )
    parser.add_argument(
        "-l",
        "--amplicon-length",
        type=int,
        help="Known amplicon length used to estimate paired-end overlap.",
    )


def _add_benchmark_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--minimum-overlap",
        type=int,
        default=DEFAULT_MINIMUM_OVERLAP,
        help="Minimum desired overlap for paired-end reads.",
    )
    parser.add_argument(
        "-l",
        "--amplicon-length",
        type=int,
        help="Known amplicon length used to estimate paired-end overlap.",
    )
    parser.add_argument(
        "--dada2-results",
        type=Path,
        help="CSV, TSV, or JSON file containing observed DADA2 outcomes for parameter sets.",
    )
    parser.add_argument(
        "--dada2-asvs",
        type=Path,
        help="CSV, TSV, or JSON file containing observed ASV sequences for parameter sets.",
    )
    parser.add_argument(
        "--ground-truth",
        type=Path,
        help="CSV, TSV, or JSON file containing expected true ASV sequences.",
    )


def _add_assay_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "-a",
        "--forward-primer",
        help="Forward primer sequence for the target assay.",
    )
    parser.add_argument(
        "-A",
        "--reverse-primer",
        help="Reverse primer sequence for the target assay.",
    )


def _build_assay_context(args: argparse.Namespace) -> AssayContext | None:
    if not any(
        value is not None
        for value in (args.forward_primer, args.reverse_primer, getattr(args, "amplicon_length", None))
    ):
        return None
    return AssayContext(
        forward_primer=args.forward_primer,
        reverse_primer=args.reverse_primer,
        amplicon_length=getattr(args, "amplicon_length", None),
    )


def run_diagnose(args: argparse.Namespace) -> str:
    profile = infer_profile(
        args.input,
        primers_already_trimmed=args.primers_already_trimmed,
    )
    profile.assay = _build_assay_context(args)
    if args.json:
        return render_json(profile)
    return render_diagnose_text(profile)


def run_recommend(args: argparse.Namespace) -> str:
    profile = infer_profile(
        args.input,
        primers_already_trimmed=args.primers_already_trimmed,
    )
    profile.assay = _build_assay_context(args)
    evaluation = None
    if args.forward_trim is not None or args.reverse_trim is not None:
        if args.forward_trim is None:
            raise ValueError("--forward-trim is required when evaluating explicit parameters.")
        if profile.paired and args.reverse_trim is None:
            raise ValueError("--reverse-trim is required for paired-end evaluation.")
        if args.forward_max_ee is None:
            raise ValueError("--forward-max-ee is required when evaluating explicit parameters.")
        if profile.paired and args.reverse_max_ee is None:
            raise ValueError("--reverse-max-ee is required for paired-end evaluation.")

        evaluation = evaluate_parameters(
            profile,
            forward_trim=args.forward_trim,
            reverse_trim=args.reverse_trim or 0,
            forward_max_expected_error=args.forward_max_ee,
            reverse_max_expected_error=args.reverse_max_ee or 0.0,
            minimum_overlap=args.minimum_overlap,
            amplicon_length=args.amplicon_length,
            forward_read_length=(
                profile.forward_summary.length_mode if profile.forward_summary is not None else None
            ),
            reverse_read_length=(
                profile.reverse_summary.length_mode if profile.reverse_summary is not None else None
            ),
        )
    recommendations = make_stub_recommendations(
        profile,
        minimum_overlap=args.minimum_overlap,
    )
    if args.json:
        return render_json(profile, recommendations, evaluation)
    return render_recommend_text(profile, recommendations, evaluation)


def run_benchmark_command(args: argparse.Namespace) -> str:
    payload = run_benchmark(
        args.input,
        minimum_overlap=args.minimum_overlap,
        primers_already_trimmed=args.primers_already_trimmed,
        assay=_build_assay_context(args),
        dada2_results_path=args.dada2_results,
        ground_truth_path=args.ground_truth,
        dada2_asvs_path=args.dada2_asvs,
    )
    if args.json:
        return json.dumps(payload, indent=2)
    return render_benchmark_text(payload)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "diagnose":
        output = run_diagnose(args)
    elif args.command == "recommend":
        output = run_recommend(args)
    elif args.command == "benchmark":
        output = run_benchmark_command(args)
    else:
        parser.error(f"Unknown command: {args.command}")
        return 2
    print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
