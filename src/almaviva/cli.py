"""Command line interface for Almaviva."""

from __future__ import annotations

import argparse
import math
from pathlib import Path

from .config import DEFAULT_MINIMUM_OVERLAP
from .models import AssayContext, DatasetWarning
from .plotting import save_recommendation_report_pdf
from .qc import infer_profile
from .retention import PairedRetentionEstimator
from .search import SearchConfig, empirical_search
from .reporting import (
    render_diagnose_text,
    render_evaluation_text,
    render_json,
    render_recommend_text,
)
from .scoring import (
    evaluate_parameters,
    make_stub_recommendations,
    summarize_user_parameter_comparison,
)

QUALITY_PROFILE_CHOICES = (
    "auto",
    "illumina_standard",
    "illumina_binned",
    "aviti",
    "legacy_phred64",
    "unknown",
)

MARKER_TYPE_CHOICES = (
    "16S",
    "18S",
    "ITS",
    "COI",
)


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

    for command_parser in (diagnose, recommend):
        _add_assay_arguments(command_parser)
    return parser


def _add_shared_input_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--quality-encoding", choices=("auto", "phred33", "phred64"),
                        default="auto", help="Explicit FASTQ encoding; empirical mode requires it.")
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
    parser.add_argument(
        "--quality-profile-type",
        choices=QUALITY_PROFILE_CHOICES,
        default="auto",
        help="Override the detected sequencing quality profile.",
    )
    parser.add_argument(
        "--plot-report",
        type=Path,
        help="Write an A4 PDF report with QC profiles and truncation annotations.",
    )
    parser.add_argument(
        "--no-plot-report",
        action="store_true",
        help="Do not generate the default PDF plot report during recommendation.",
    )


def _add_recommend_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--search-mode", choices=("legacy", "empirical-pareto"), default="legacy")
    parser.add_argument("--sample-map", type=Path,
                        help="TSV: file_pair, sample_id, role (sample/control); empirical search only.")
    parser.add_argument("--trim-step", type=int, default=25)
    parser.add_argument("--ee-grid", type=float, nargs="+", default=[0.05, 0.1, 0.5, 1, 2, 4])
    parser.add_argument("--retention-tolerance", type=float, default=0.02)
    parser.add_argument("--min-sample-retention", type=float, default=0.0)
    parser.add_argument("--max-candidates", type=int, default=10)
    parser.add_argument("--max-evaluations", type=int, default=5000)
    parser.add_argument("--retention-model", choices=("legacy", "empirical"), default="legacy",
                        help="Compare legacy scoring with empirical paired filter retention.")
    parser.add_argument("--sample-pairs", type=int, default=2000)
    parser.add_argument("--pair-sampling", choices=("head", "reservoir"), default="head",
                        help="Reservoir reads all records; head checks only the sampled prefix.")
    parser.add_argument("--sampling-seed", type=int, default=0)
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


def _add_assay_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("-l", "--amplicon-length", type=int,
                        help="Amplicon length in supplied FASTQ coordinates by default.")
    parser.add_argument("--amplicon-length-max", type=int,
                        help="Conservative upper amplicon length for overlap checks.")
    parser.add_argument("--amplicon-length-basis", choices=("input", "primer-inclusive"),
                        default="input", help="Convert primer-inclusive lengths if primers are removed.")
    parser.add_argument(
        "--marker-type",
        choices=MARKER_TYPE_CHOICES,
        default="16S",
        help="Marker-specific recommendation mode. Default: 16S.",
    )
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
    parser.add_argument(
        "--almaviva-url",
        default="https://github.com/EBosi/almaviva",
        help="Repository URL to cite in generated reports.",
    )
    parser.add_argument(
        "--ampwrap-url",
        default="https://github.com/LDoni/AmpWrap",
        help="Optional AmpWrap repository URL to cite in generated reports.",
    )


def _build_assay_context(args: argparse.Namespace) -> AssayContext | None:
    length = args.amplicon_length
    upper = args.amplicon_length_max
    for value in (length, upper):
        if value is not None and value <= 0:
            raise ValueError("Amplicon lengths must be positive.")
    if upper is not None and (length is None or upper < length):
        raise ValueError("--amplicon-length-max requires --amplicon-length and must be >= it.")
    removed = 0
    if args.amplicon_length_basis == "primer-inclusive" and args.primers_already_trimmed:
        if not length or not args.forward_primer or not args.reverse_primer:
            raise ValueError("Converting primer-inclusive lengths requires length and both primers.")
        primers = (args.forward_primer.upper(), args.reverse_primer.upper())
        if any(set(primer) - set("ACGTRYKMSWBDHVN") for primer in primers):
            raise ValueError("Primer sequences must contain only IUPAC DNA symbols.")
        removed = sum(map(len, primers))
        length -= removed
        upper = upper - removed if upper is not None else None
        if length <= 0:
            raise ValueError("Amplicon length must exceed the combined primer length.")
    if not any(
        value is not None
        for value in (args.forward_primer, args.reverse_primer, getattr(args, "amplicon_length", None))
    ) and args.marker_type == "16S":
        return None
    return AssayContext(
        marker_type=getattr(args, "marker_type", "16S"),
        forward_primer=args.forward_primer,
        reverse_primer=args.reverse_primer,
        amplicon_length=length,
        amplicon_length_max=upper,
        provided_length_basis=args.amplicon_length_basis,
        primer_bases_removed=removed,
        ampwrap_repository_url=getattr(args, "ampwrap_url", None),
        almaviva_repository_url=getattr(args, "almaviva_url", None),
    )


def _apply_quality_profile_override(profile, args: argparse.Namespace) -> None:
    if args.quality_profile_type != "auto":
        profile.quality_profile_type = args.quality_profile_type


def _append_assay_context_warnings(profile) -> None:
    if not profile.paired:
        return
    if profile.assay is None:
        profile.warnings.append(
            DatasetWarning(
                code="missing_assay_context",
                severity="warning",
                message=(
                    "Paired-end recommendations are being made without assay context. "
                    "Provide primers and amplicon length to estimate overlap reliably."
                ),
            )
        )
        return
    if profile.assay.amplicon_length is None:
        profile.warnings.append(
            DatasetWarning(
                code="missing_amplicon_length",
                severity="warning",
                message=(
                    "Amplicon length is missing for paired-end data. "
                    "Overlap-sensitive recommendations are lower confidence until it is provided."
                ),
            )
        )


def run_diagnose(args: argparse.Namespace) -> str:
    profile = infer_profile(
        args.input,
        primers_already_trimmed=args.primers_already_trimmed,
        quality_encoding=args.quality_encoding,
    )
    _apply_quality_profile_override(profile, args)
    profile.assay = _build_assay_context(args)
    _append_assay_context_warnings(profile)
    if args.json:
        return render_json(profile)
    return render_diagnose_text(profile)


def run_recommend(args: argparse.Namespace) -> str:
    assay = _build_assay_context(args)
    search_config = None
    if args.search_mode == "empirical-pareto":
        if args.retention_model != "empirical" or assay is None or assay.overlap_length is None:
            raise ValueError("Empirical search requires --retention-model empirical and amplicon length.")
        if any(value is not None for value in (args.forward_trim, args.reverse_trim,
                                              args.forward_max_ee, args.reverse_max_ee)):
            raise ValueError("Explicit parameter evaluation uses --search-mode legacy; its score "
                             "cannot be compared with empirical policy ranks.")
        search_config = SearchConfig(args.trim_step, tuple(args.ee_grid), args.retention_tolerance,
                                     args.min_sample_retention, args.max_candidates, args.max_evaluations)
    elif args.sample_map is not None:
        raise ValueError("--sample-map requires --search-mode empirical-pareto.")
    if args.minimum_overlap <= 0 or args.sample_pairs <= 0:
        raise ValueError("Minimum overlap and sample pair count must be positive.")
    for value in (args.forward_trim, args.reverse_trim):
        if value is not None and value <= 0:
            raise ValueError("Truncation lengths must be positive.")
    for value in (args.forward_max_ee, args.reverse_max_ee):
        if value is not None and (not math.isfinite(value) or value < 0):
            raise ValueError("maxEE must be finite and nonnegative.")
    retention_estimator = None
    if args.retention_model == "empirical":
        if not args.primers_already_trimmed or args.quality_encoding == "auto":
            raise ValueError("Empirical mode requires --primers-already-trimmed and explicit "
                             "--quality-encoding; truncLen refers to the supplied trimmed reads.")
        retention_estimator = PairedRetentionEstimator.from_directory(
            args.input, sample_pairs=args.sample_pairs, sampling=args.pair_sampling,
            seed=args.sampling_seed, encoding=args.quality_encoding,
        )
    profile = infer_profile(
        args.input,
        primers_already_trimmed=args.primers_already_trimmed,
        quality_encoding=args.quality_encoding,
    )
    _apply_quality_profile_override(profile, args)
    profile.assay = assay
    _append_assay_context_warnings(profile)
    evaluation = None
    if any(value is not None for value in (args.forward_trim, args.reverse_trim,
                                          args.forward_max_ee, args.reverse_max_ee)):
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
            retention_estimator=retention_estimator,
            forward_trim=args.forward_trim,
            reverse_trim=args.reverse_trim or 0,
            forward_max_expected_error=args.forward_max_ee,
            reverse_max_expected_error=args.reverse_max_ee or 0.0,
            minimum_overlap=args.minimum_overlap,
            amplicon_length=assay.overlap_length if assay else None,
            forward_read_length=(
                profile.forward_summary.length_mode if profile.forward_summary is not None else None
            ),
            reverse_read_length=(
                profile.reverse_summary.length_mode if profile.reverse_summary is not None else None
            ),
        )
    search_summary = None
    if search_config is not None:
        recommendations, search_summary = empirical_search(
            profile, retention_estimator, minimum_overlap=args.minimum_overlap,
            config=search_config, sample_map=args.sample_map,
        )
    else:
        recommendations = make_stub_recommendations(
            profile, retention_estimator=retention_estimator, minimum_overlap=args.minimum_overlap,
        )
    if evaluation is not None:
        evaluation.comparison = summarize_user_parameter_comparison(evaluation, recommendations)
    plot_path = args.plot_report
    if plot_path is None and not args.no_plot_report:
        plot_path = Path.cwd() / "almaviva_report.pdf"
    if plot_path is not None:
        save_recommendation_report_pdf(
            plot_path,
            profile=profile,
            recommendations=recommendations,
            evaluation=evaluation,
        )
    if args.json:
        return render_json(profile, recommendations, evaluation, search_summary=search_summary)
    output = render_recommend_text(profile, recommendations, evaluation)
    if search_summary is not None:
        output += (f"\nEmpirical search: {search_summary['status']}"
                   f"; evaluated={search_summary['evaluated_candidates']}"
                   f"; frontier={search_summary['frontier_candidates']}"
                   "\nScore is negative policy rank, not confidence or a legacy heuristic score.")
    return output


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
