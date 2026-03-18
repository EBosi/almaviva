"""Command line interface for Almaviva."""

from __future__ import annotations

import argparse
from pathlib import Path

from .config import DEFAULT_MINIMUM_OVERLAP
from .qc import infer_profile
from .reporting import render_diagnose_text, render_json, render_recommend_text
from .scoring import make_stub_recommendations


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
    recommend.add_argument(
        "--minimum-overlap",
        type=int,
        default=DEFAULT_MINIMUM_OVERLAP,
        help="Minimum desired overlap for paired-end reads.",
    )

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


def run_diagnose(args: argparse.Namespace) -> str:
    profile = infer_profile(
        args.input,
        primers_already_trimmed=args.primers_already_trimmed,
    )
    if args.json:
        return render_json(profile)
    return render_diagnose_text(profile)


def run_recommend(args: argparse.Namespace) -> str:
    profile = infer_profile(
        args.input,
        primers_already_trimmed=args.primers_already_trimmed,
    )
    recommendations = make_stub_recommendations(
        profile,
        minimum_overlap=args.minimum_overlap,
    )
    if args.json:
        return render_json(profile, recommendations)
    return render_recommend_text(profile, recommendations)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "diagnose":
        output = run_diagnose(args)
    elif args.command == "recommend":
        output = run_recommend(args)
    else:
        parser.error(f"Unknown command: {args.command}")
        return 2
    print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

