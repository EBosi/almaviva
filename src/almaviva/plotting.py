"""Plotting helpers for Almaviva analysis reports."""

from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from . import __version__ as PACKAGE_VERSION
from .models import DatasetProfile, EvaluationResult, Recommendation, ReadSummary, selection_summary

MODE_COLORS = {
    "strict_quality": "#d62728",
    "balanced": "#1f77b4",
    "high_retention": "#2ca02c",
    "figaro_like": "#8c564b",
    "user": "#9467bd",
}


def save_recommendation_report_pdf(
    output_path: str | Path,
    *,
    profile: DatasetProfile,
    recommendations: list[Recommendation],
    evaluation: EvaluationResult | None = None,
) -> Path:
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with PdfPages(output_path) as pdf:
        fig = plt.figure(figsize=(8.27, 11.69))
        grid = fig.add_gridspec(2, 2, height_ratios=[1.1, 0.9], hspace=0.35, wspace=0.24)

        ax_forward = fig.add_subplot(grid[0, 0])
        ax_reverse = fig.add_subplot(grid[0, 1])
        ax_overlap = fig.add_subplot(grid[1, 0])
        ax_summary = fig.add_subplot(grid[1, 1])

        _plot_quality_panel(
            ax_forward,
            "Forward quality profile",
            profile.forward_summary,
            recommendations,
            evaluation,
            read_key="forward",
        )
        _plot_quality_panel(
            ax_reverse,
            "Reverse quality profile",
            profile.reverse_summary,
            recommendations,
            evaluation,
            read_key="reverse",
        )
        _plot_overlap_panel(ax_overlap, profile, recommendations, evaluation)
        _plot_summary_panel(ax_summary, profile, recommendations, evaluation)

        footer_lines = _report_footer_lines(profile)
        fig.text(
            0.06,
            0.03,
            "\n".join(footer_lines),
            ha="left",
            va="bottom",
            fontsize=7.5,
            color="#444444",
        )

        fig.suptitle("Almaviva run report", fontsize=15, y=0.98)
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

    return output_path


def _plot_quality_panel(
    ax,
    title: str,
    summary: ReadSummary | None,
    recommendations: list[Recommendation],
    evaluation: EvaluationResult | None,
    *,
    read_key: str,
) -> None:
    ax.set_title(title)
    ax.set_xlabel("Cycle")
    ax.set_ylabel("Q score")

    if summary is None or not summary.cycle_mean_quality:
        ax.text(0.5, 0.5, "Unavailable", ha="center", va="center", transform=ax.transAxes)
        ax.set_axis_off()
        return

    cycles = list(range(1, len(summary.cycle_mean_quality) + 1))
    ax.plot(cycles, summary.cycle_mean_quality, color="#222222", linewidth=1.8, label="Mean")
    if summary.cycle_quality_p25:
        ax.plot(cycles, summary.cycle_quality_p25, color="#777777", linewidth=1.4, linestyle="--", label="P25")

    for recommendation in recommendations:
        trunc = recommendation.forward_trim if read_key == "forward" else recommendation.reverse_trim
        if trunc and trunc > 0:
            color = MODE_COLORS.get(recommendation.mode, "#999999")
            ax.axvspan(max(trunc - 1, 0), trunc + 1, color=color, alpha=0.12)
            ax.axvline(trunc, color=color, linewidth=1.4, alpha=0.9)

    if evaluation is not None:
        trunc = evaluation.forward_trim if read_key == "forward" else evaluation.reverse_trim
        if trunc and trunc > 0:
            color = MODE_COLORS["user"]
            ax.axvspan(max(trunc - 1, 0), trunc + 1, color=color, alpha=0.18)
            ax.axvline(trunc, color=color, linewidth=1.6, linestyle=":", alpha=0.95)

    ax.set_xlim(1, len(cycles))
    ax.set_ylim(bottom=0)
    ax.grid(True, axis="y", alpha=0.25)
    ax.legend(loc="lower left", fontsize=8)


def _plot_overlap_panel(
    ax,
    profile: DatasetProfile,
    recommendations: list[Recommendation],
    evaluation: EvaluationResult | None,
) -> None:
    ax.set_title("Overlap simulation from truncation")

    amplicon_length = profile.assay.overlap_length if profile.assay is not None else None
    if not profile.paired or amplicon_length is None or amplicon_length <= 0:
        ax.set_axis_off()
        ax.text(
            0.5,
            0.5,
            "Overlap simulation requires paired-end reads and a known amplicon length.",
            ha="center",
            va="center",
            fontsize=9,
            transform=ax.transAxes,
        )
        return

    plotted_rows: list[tuple[str, int, int, str, int | None]] = []
    minimum_overlap = _infer_minimum_overlap(recommendations, evaluation)
    for recommendation in recommendations:
        plotted_rows.append(
            (
                recommendation.mode,
                recommendation.forward_trim,
                recommendation.reverse_trim,
                MODE_COLORS.get(recommendation.mode, "#999999"),
                recommendation.estimated_overlap,
            )
        )
    if evaluation is not None:
        plotted_rows.append(
            (
                "user",
                evaluation.forward_trim,
                evaluation.reverse_trim,
                MODE_COLORS["user"],
                evaluation.estimated_overlap,
            )
        )

    if not plotted_rows:
        ax.set_axis_off()
        ax.text(0.5, 0.5, "No admissible candidate to plot.", ha="center", va="center",
                transform=ax.transAxes)
        return
    ax.set_xlim(0, amplicon_length)
    ax.set_ylim(-0.5, len(plotted_rows) - 0.5)
    ax.set_xlabel("Amplicon coordinate (nt)")
    ax.set_yticks(range(len(plotted_rows)))
    ax.set_yticklabels([row[0] for row in plotted_rows], fontsize=8)
    ax.grid(True, axis="x", alpha=0.2)

    ax.axvspan(0, amplicon_length, color="#f4f4f4", alpha=0.8, zorder=0)
    ax.text(
        amplicon_length / 2,
        len(plotted_rows) - 0.35,
        f"Amplicon length = {amplicon_length} nt",
        ha="center",
        va="bottom",
        fontsize=8,
    )
    if minimum_overlap is not None:
        ax.text(
            0.01,
            0.98,
            f"Required overlap >= {minimum_overlap} nt",
            ha="left",
            va="top",
            fontsize=8,
            transform=ax.transAxes,
            bbox={"facecolor": "white", "edgecolor": "#cccccc", "boxstyle": "round,pad=0.2"},
        )

    for index, (label, forward_trim, reverse_trim, color, overlap) in enumerate(plotted_rows):
        y = len(plotted_rows) - 1 - index
        forward_end = min(max(forward_trim, 0), amplicon_length)
        reverse_start = max(amplicon_length - max(reverse_trim, 0), 0)

        ax.plot([0, forward_end], [y + 0.12, y + 0.12], color=color, linewidth=6, solid_capstyle="butt")
        ax.plot(
            [reverse_start, amplicon_length],
            [y - 0.12, y - 0.12],
            color=color,
            linewidth=6,
            solid_capstyle="butt",
            alpha=0.9,
        )

        overlap_start = max(reverse_start, 0)
        overlap_end = min(forward_end, amplicon_length)
        if overlap_end > overlap_start:
            ax.axvspan(overlap_start, overlap_end, ymin=(y - 0.28) / max(len(plotted_rows), 1), ymax=(y + 0.28) / max(len(plotted_rows), 1), color=color, alpha=0.12)

        overlap_label = overlap if overlap is not None else "NA"
        overlap_ok = overlap is not None and (minimum_overlap is None or overlap >= minimum_overlap)
        ax.text(
            amplicon_length,
            y,
            f" overlap={overlap_label}" + (" ok" if overlap_ok else " low"),
            ha="left",
            va="center",
            fontsize=8,
            color=color if overlap_ok else "#b22222",
        )

    ax.margins(x=0.08)


def _plot_summary_panel(
    ax,
    profile: DatasetProfile,
    recommendations: list[Recommendation],
    evaluation: EvaluationResult | None,
) -> None:
    ax.set_axis_off()
    rows = [["Mode", "F trim", "R trim", "F maxEE", "R maxEE", "Score", "Eligibility"]]
    for recommendation in recommendations:
        rows.append(
            [
                recommendation.mode,
                str(recommendation.forward_trim),
                str(recommendation.reverse_trim),
                f"{recommendation.forward_max_expected_error:.1f}",
                f"{recommendation.reverse_max_expected_error:.1f}",
                f"{recommendation.score:.2f}",
                recommendation.eligibility,
            ]
        )
    if evaluation is not None:
        rows.append(
            [
                "user",
                str(evaluation.forward_trim),
                str(evaluation.reverse_trim),
                f"{evaluation.forward_max_expected_error:.1f}",
                f"{evaluation.reverse_max_expected_error:.1f}",
                f"{evaluation.score:.2f}",
                evaluation.eligibility,
            ]
        )

    if len(rows) > 1:
        table = ax.table(
            cellText=rows[1:],
            colLabels=rows[0],
            loc="upper center",
            cellLoc="center",
            colLoc="center",
        )
        table.auto_set_font_size(False)
        table.set_fontsize(8)
        table.scale(1.15, 1.35)
    ax.set_title("Recommendation summary", pad=10)

    selection = selection_summary(recommendations)
    lines = [
        f"Selection: {selection['status']}; mode: {selection['selected_mode'] or 'none'}",
        f"Samples: {profile.sample_count}",
        f"Paired-end: {'yes' if profile.paired else 'no'}",
        f"Quality profile: {profile.quality_profile_type}",
        f"Read length range: {profile.read_length_min}-{profile.read_length_max}",
    ]
    if recommendations and "search" in recommendations[0].diagnostics:
        lines.append("Score = negative policy rank (not confidence).")
        robust = recommendations[0].diagnostics["robustness"]
        lines.append(f"Top candidate worst sample retention: {robust['worst_sample_retention']:.1%}")
    if profile.assay is not None:
        lines.append(
            "Amplicon length: "
            f"{profile.assay.overlap_length if profile.assay.overlap_length is not None else 'unknown'}"
        )
    if evaluation is not None:
        lines.extend(
            [
                f"User score: {evaluation.score:.2f}",
                f"User verdict: {evaluation.quality_verdict}",
                f"User post-filter retention estimate: {evaluation.effective_retention:.1%}",
            ]
        )
    legend_lines = [
        "Bands in the top panels mark truncation positions.",
        "Filled colors: built-in recommendation modes.",
        "Purple dotted line: user truncation, when present.",
        "",
        *lines,
    ]
    ax.text(
        0.0,
        -0.02,
        "\n".join(legend_lines),
        ha="left",
        va="top",
        fontsize=8,
        transform=ax.transAxes,
    )


def _report_footer_lines(profile: DatasetProfile) -> list[str]:
    assay = profile.assay
    almaviva_url = (
        assay.almaviva_repository_url
        if assay is not None and assay.almaviva_repository_url
        else "https://github.com/EBosi/almaviva"
    )
    ampwrap_url = assay.ampwrap_repository_url if assay is not None else None

    return [
        f"Generated by Almaviva v{_resolve_package_version()}",
        "Citation: Almaviva, an explainable trim recommendation engine for amplicon workflows.",
        f"Repository: {almaviva_url}",
        (
            f"AmpWrap integration repository: {ampwrap_url}"
            if ampwrap_url
            else "AmpWrap integration repository: not specified"
        ),
    ]


def _infer_minimum_overlap(
    recommendations: list[Recommendation],
    evaluation: EvaluationResult | None,
) -> int | None:
    for recommendation in recommendations:
        if recommendation.overlap_margin is not None:
            return recommendation.estimated_overlap - recommendation.overlap_margin
    if evaluation is not None and evaluation.estimated_overlap is not None:
        comparison = evaluation.comparison or {}
        trim_delta = comparison.get("trim_delta_vs_closest")
        if isinstance(trim_delta, dict):
            return None
    return None


def _resolve_package_version() -> str:
    try:
        return version("almaviva")
    except PackageNotFoundError:
        return PACKAGE_VERSION
