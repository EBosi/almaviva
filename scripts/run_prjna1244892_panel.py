#!/usr/bin/env python3
"""Run the full PRJNA1244892 DADA2 + truth-metrics panel."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path


ROOT = Path("/home/bosi/almaviva")
RSCRIPT = Path("/home/bosi/miniforge3/envs/almaviva-benchmark/bin/Rscript")
RUNNER = ROOT / "scripts" / "run_single_dada2_benchmark.R"
METRICS = ROOT / "scripts" / "mock_truth_metrics.py"
RUNS_ROOT = ROOT / "benchmark_runs" / "marker_prjna1244892"
OUT_ROOT = ROOT / "benchmark_runs" / "marker_prjna1244892_results"


CONFIGS = [
    {
        "run": "SRR32937398",
        "truth": Path("/tmp/prjna1244892_16s_even.tsv"),
        "title": "PRJNA1244892 16S even: expected vs observed",
        "forward_trim": 287,
        "reverse_trim": 296,
        "forward_max_ee": 1.5,
        "reverse_max_ee": 1.5,
        "forward_trimleft": 19,
        "reverse_trimleft": 20,
    },
    {
        "run": "SRR32937397",
        "truth": Path("/tmp/prjna1244892_16s_staggered.tsv"),
        "title": "PRJNA1244892 16S staggered: expected vs observed",
        "forward_trim": 272,
        "reverse_trim": 272,
        "forward_max_ee": 1.2,
        "reverse_max_ee": 1.8,
        "forward_trimleft": 19,
        "reverse_trimleft": 20,
    },
    {
        "run": "SRR32937396",
        "truth": Path("/tmp/prjna1244892_18s_even.tsv"),
        "title": "PRJNA1244892 18S V4 even: expected vs observed",
        "forward_trim": 287,
        "reverse_trim": 299,
        "forward_max_ee": 1.5,
        "reverse_max_ee": 1.5,
        "forward_trimleft": 20,
        "reverse_trimleft": 18,
    },
    {
        "run": "SRR32937395",
        "truth": Path("/tmp/prjna1244892_18s_staggered.tsv"),
        "title": "PRJNA1244892 18S V4 staggered: expected vs observed",
        "forward_trim": 287,
        "reverse_trim": 299,
        "forward_max_ee": 1.5,
        "reverse_max_ee": 1.5,
        "forward_trimleft": 20,
        "reverse_trimleft": 18,
    },
    {
        "run": "SRR32937394",
        "truth": Path("/tmp/prjna1244892_18s_even.tsv"),
        "title": "PRJNA1244892 18S V9 even: expected vs observed",
        "forward_trim": 137,
        "reverse_trim": 149,
        "forward_max_ee": 1.5,
        "reverse_max_ee": 1.5,
        "forward_trimleft": 15,
        "reverse_trimleft": 20,
    },
    {
        "run": "SRR32937393",
        "truth": Path("/tmp/prjna1244892_18s_staggered.tsv"),
        "title": "PRJNA1244892 18S V9 staggered: expected vs observed",
        "forward_trim": 137,
        "reverse_trim": 149,
        "forward_max_ee": 1.5,
        "reverse_max_ee": 1.5,
        "forward_trimleft": 15,
        "reverse_trimleft": 20,
    },
]


def run_cmd(args: list[str]) -> None:
    subprocess.run(args, check=True)


def main() -> int:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    summary = []
    for cfg in CONFIGS:
        run_id = cfg["run"]
        input_dir = RUNS_ROOT / run_id / "illumina_input"
        out_dir = OUT_ROOT / run_id
        metrics_dir = out_dir / "metrics"
        out_dir.mkdir(parents=True, exist_ok=True)

        run_cmd(
            [
                str(RSCRIPT),
                str(RUNNER),
                "--input-dir",
                str(input_dir),
                "--output-dir",
                str(out_dir),
                "--forward-trim",
                str(cfg["forward_trim"]),
                "--reverse-trim",
                str(cfg["reverse_trim"]),
                "--forward-max-ee",
                str(cfg["forward_max_ee"]),
                "--reverse-max-ee",
                str(cfg["reverse_max_ee"]),
                "--forward-trimleft",
                str(cfg["forward_trimleft"]),
                "--reverse-trimleft",
                str(cfg["reverse_trimleft"]),
                "--nbases",
                "50000",
                "--multithread",
                "false",
            ]
        )

        run_cmd(
            [
                "python",
                str(METRICS),
                "--expected-tsv",
                str(cfg["truth"]),
                "--dada2-asvs",
                str(out_dir / "asvs.tsv"),
                "--forward-trim",
                str(cfg["forward_trim"]),
                "--reverse-trim",
                str(cfg["reverse_trim"]),
                "--forward-max-ee",
                str(cfg["forward_max_ee"]),
                "--reverse-max-ee",
                str(cfg["reverse_max_ee"]),
                "--output-dir",
                str(metrics_dir),
                "--title",
                cfg["title"],
            ]
        )

        metrics_path = metrics_dir / "truth_metrics.tsv"
        metrics = {}
        with metrics_path.open() as handle:
            next(handle)
            for line in handle:
                key, value = line.rstrip("\n").split("\t", 1)
                metrics[key] = value
        summary.append({"run": run_id, **metrics})

    summary_path = OUT_ROOT / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
