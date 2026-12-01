#!/usr/bin/env python3
"""Run the PRJNA1244892 FIGARO + DADA2 + truth-metrics panel."""

from __future__ import annotations

import csv
import json
import os
import statistics
import subprocess
from pathlib import Path


ROOT = Path("/home/bosi/almaviva")
RSCRIPT = Path("/home/bosi/miniforge3/envs/almaviva-benchmark/bin/Rscript")
RUNNER = ROOT / "scripts" / "run_single_dada2_benchmark.R"
METRICS = ROOT / "scripts" / "mock_truth_metrics.py"
FIGARO_PYTHON = Path("/home/bosi/miniforge3/envs/almaviva-benchmark/bin/python")
FIGARO_SCRIPT = Path("/home/bosi/miniforge3/envs/almaviva-benchmark/bin/figaro.py")
FIGARO_PYTHONPATH = "/home/bosi/miniforge3/envs/almaviva-benchmark/lib/python3.9/site-packages"
RUNS_ROOT = ROOT / "benchmark_runs" / "marker_prjna1244892"
OUT_ROOT = ROOT / "benchmark_runs" / "marker_prjna1244892_figaro"


CONFIGS = [
    {
        "run": "SRR32937398",
        "truth": Path("/tmp/prjna1244892_16s_even_amplicon.tsv"),
        "title": "PRJNA1244892 16S even FIGARO: expected vs observed",
        "forward_trimleft": 19,
        "reverse_trimleft": 20,
    },
    {
        "run": "SRR32937397",
        "truth": Path("/tmp/prjna1244892_16s_staggered_amplicon.tsv"),
        "title": "PRJNA1244892 16S staggered FIGARO: expected vs observed",
        "forward_trimleft": 19,
        "reverse_trimleft": 20,
    },
    {
        "run": "SRR32937396",
        "truth": Path("/tmp/prjna1244892_18s_even_v4_amplicon.tsv"),
        "title": "PRJNA1244892 18S V4 even FIGARO: expected vs observed",
        "forward_trimleft": 20,
        "reverse_trimleft": 18,
    },
    {
        "run": "SRR32937395",
        "truth": Path("/tmp/prjna1244892_18s_staggered_v4_amplicon.tsv"),
        "title": "PRJNA1244892 18S V4 staggered FIGARO: expected vs observed",
        "forward_trimleft": 20,
        "reverse_trimleft": 18,
    },
    {
        "run": "SRR32937394",
        "truth": Path("/tmp/prjna1244892_18s_even_v9_amplicon.tsv"),
        "title": "PRJNA1244892 18S V9 even FIGARO: expected vs observed",
        "forward_trimleft": 15,
        "reverse_trimleft": 20,
    },
    {
        "run": "SRR32937393",
        "truth": Path("/tmp/prjna1244892_18s_staggered_v9_amplicon.tsv"),
        "title": "PRJNA1244892 18S V9 staggered FIGARO: expected vs observed",
        "forward_trimleft": 15,
        "reverse_trimleft": 20,
    },
]


def run_cmd(args: list[str], *, env: dict[str, str] | None = None) -> None:
    subprocess.run(args, check=True, env=env)


def median_amplicon_length(path: Path) -> int:
    lengths: list[int] = []
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            lengths.append(len(row["sequence"]))
    if not lengths:
        raise ValueError(f"No sequences found in {path}")
    return int(round(statistics.median(lengths)))


def pick_figaro_candidate(path: Path) -> dict:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(payload, list):
        if not payload:
            raise ValueError(f"Empty FIGARO payload in {path}")
        return payload[0]
    return payload


def symlink_figaro_input(input_dir: Path, figaro_input: Path) -> None:
    figaro_input.mkdir(parents=True, exist_ok=True)
    for fq in input_dir.glob("*.fastq.gz"):
        link = figaro_input / fq.name
        link.unlink(missing_ok=True)
        link.symlink_to(fq)


def main() -> int:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    summary: list[dict] = []
    for cfg in CONFIGS:
        run_id = cfg["run"]
        input_dir = RUNS_ROOT / run_id / "illumina_input"
        out_dir = OUT_ROOT / run_id
        figaro_dir = out_dir / "figaro"
        figaro_input = out_dir / "figaro_input"
        metrics_dir = out_dir / "metrics"
        out_dir.mkdir(parents=True, exist_ok=True)

        amplicon_length = median_amplicon_length(cfg["truth"])
        symlink_figaro_input(input_dir, figaro_input)

        env = dict(os.environ)
        env["PYTHONPATH"] = FIGARO_PYTHONPATH
        run_cmd(
            [
                str(FIGARO_PYTHON),
                str(FIGARO_SCRIPT),
                "-i",
                str(figaro_input),
                "-o",
                str(figaro_dir),
                "-a",
                str(amplicon_length),
                "-f",
                "1",
                "-r",
                "1",
                "-F",
                "illumina",
            ],
            env=env,
        )
        figaro = pick_figaro_candidate(figaro_dir / "trimParameters.json")
        forward_trim, reverse_trim = figaro["trimPosition"]
        forward_max_ee, reverse_max_ee = figaro["maxExpectedError"]

        run_cmd(
            [
                str(RSCRIPT),
                str(RUNNER),
                "--input-dir",
                str(input_dir),
                "--output-dir",
                str(out_dir),
                "--forward-trim",
                str(forward_trim),
                "--reverse-trim",
                str(reverse_trim),
                "--forward-max-ee",
                str(forward_max_ee),
                "--reverse-max-ee",
                str(reverse_max_ee),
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
                str(forward_trim),
                "--reverse-trim",
                str(reverse_trim),
                "--forward-max-ee",
                str(forward_max_ee),
                "--reverse-max-ee",
                str(reverse_max_ee),
                "--output-dir",
                str(metrics_dir),
                "--title",
                cfg["title"],
            ]
        )

        metrics = {}
        with (metrics_dir / "truth_metrics.tsv").open() as handle:
            next(handle)
            for line in handle:
                key, value = line.rstrip("\n").split("\t", 1)
                metrics[key] = value
        summary.append(
            {
                "run": run_id,
                "forward_trim": forward_trim,
                "reverse_trim": reverse_trim,
                "forward_max_ee": forward_max_ee,
                "reverse_max_ee": reverse_max_ee,
                **metrics,
            }
        )

    (OUT_ROOT / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
