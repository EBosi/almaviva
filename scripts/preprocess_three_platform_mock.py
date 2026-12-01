#!/usr/bin/env python3
"""QC and common primer preprocessing for the confirmed ID4489 experiment.

Two concurrent jobs at most, each limited to two tool threads. Originals are
read-only. Output directory must be new. Cutadapt validates paired records.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time

COMP = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def write_tsv(path, rows):
    if not rows:
        raise ValueError(f"No rows for {path}")
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workspace", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    workspace, output = args.workspace.resolve(), args.output.resolve()
    metadata = workspace / "analyses/three_platform_mock/metadata"
    config = json.loads((metadata / "experiment.json").read_text())
    decision = config["preprocessing_decision"]
    forward, reverse = decision["forward"], decision["reverse"]
    rows = list(csv.DictReader((metadata / "raw_manifest.tsv").open(), delimiter="\t"))
    if len(rows) != 36:
        raise ValueError("Expected exactly 36 FASTQ files in the experiment manifest.")
    paired = {}
    for row in rows:
        key = row["technology"], row["sample"]
        if row["direction"] in paired.setdefault(key, {}):
            raise ValueError(f"Duplicate input: {key}")
        paired[key][row["direction"]] = Path(row["path"])
    if len(paired) != 18 or any(set(pair) != {"1", "2"} for pair in paired.values()):
        raise ValueError("Expected 18 complete pairs of files.")
    output.mkdir(parents=True, exist_ok=False)
    logs = output / "logs"
    logs.mkdir()

    def run(name, command, stdout_path=None):
        record = {"command": [str(arg) for arg in command], "started": time.time()}
        (logs / f"{name}.command.json").write_text(json.dumps(record, indent=2) + "\n")
        with (stdout_path or logs / f"{name}.stdout.log").open("w") as stdout, (logs / f"{name}.stderr.log").open("w") as stderr:
            result = subprocess.run(command, stdout=stdout, stderr=stderr)
        record.update(returncode=result.returncode, finished=time.time())
        (logs / f"{name}.command.json").write_text(json.dumps(record, indent=2) + "\n")
        if result.returncode:
            raise RuntimeError(f"{name} failed: see {logs}")

    versions = {tool: subprocess.check_output([tool, flag], text=True).strip()
                for tool, flag in (("cutadapt", "--version"), ("fastqc", "--version"), ("seqkit", "version"))}
    provenance = {"tools": versions, "configuration": config, "threads_per_tool": 2,
                  "maximum_concurrent_tool_jobs": 2,
                  "pipeline_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  "started": time.time()}
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print("Computing input hashes and verifying delivered AVITI MD5 checksums", flush=True)
    checksums = []
    expected_md5 = {Path(line.split()[1]).name: line.split()[0]
                    for line in (workspace / "AVITI/md5sum.txt").read_text().splitlines() if line.strip()}
    for row in rows:
        path = Path(row["path"])
        sha, md5 = hashlib.sha256(), hashlib.md5()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
                sha.update(chunk)
                md5.update(chunk)
        expected = expected_md5.get(path.name) if row["technology"] == "AVITI" else None
        status = "matched" if expected == md5.hexdigest() else "not_supplied" if expected is None else "MISMATCH"
        checksums.append({**row, "sha256": sha.hexdigest(), "md5": md5.hexdigest(), "delivery_md5": status})
        if status == "MISMATCH":
            raise ValueError(f"Delivered checksum mismatch: {path}")
    write_tsv(output / "input_checksums.tsv", checksums)
    print("Reading full raw FASTQs for sequence statistics", flush=True)
    run("raw_stats", ["seqkit", "stats", "-a", "-T", "-j", "2", *[row["path"] for row in rows]], output / "raw_stats.tsv")

    def fastqc(stage, files):
        qc_dir = output / f"fastqc_{stage}"
        qc_dir.mkdir()
        for technology in sorted({row["technology"] for row in files}):
            destination = qc_dir / technology
            destination.mkdir()
            paths = [row["path"] for row in files if row["technology"] == technology]
            run(f"fastqc_{stage}_{technology}", ["fastqc", "-t", "2", "-o", str(destination), *paths])
        print(f"FastQC {stage} complete", flush=True)

    trimmed_rows, summary = [], []
    with ThreadPoolExecutor(max_workers=1) as pool:
        raw_qc = pool.submit(fastqc, "raw", rows)
        for (technology, sample), paths in sorted(paired.items()):
            directory = output / "trimmed" / technology
            excluded = output / "untrimmed" / technology
            directory.mkdir(parents=True, exist_ok=True)
            excluded.mkdir(parents=True, exist_ok=True)
            out_f, out_r = directory / f"{sample}_R1.fastq.gz", directory / f"{sample}_R2.fastq.gz"
            report = logs / f"trim_{technology}_{sample}.json"
            command = ["cutadapt", "-j", "2", "-e", str(decision["error_rate"]), "-O", "12",
                       "-a", f"F=^{forward}...{reverse.translate(COMP)[::-1]}",
                       "-A", f"R=^{reverse}...{forward.translate(COMP)[::-1]}",
                       "--pair-filter", "any", "--minimum-length", "20",
                       "--untrimmed-output", str(excluded / f"{sample}_R1.fastq.gz"),
                       "--untrimmed-paired-output", str(excluded / f"{sample}_R2.fastq.gz"),
                       "--json", str(report), "-o", str(out_f), "-p", str(out_r),
                       str(paths["1"]), str(paths["2"])]
            print(f"Trimming {technology} {sample}", flush=True)
            run(f"cutadapt_{technology}_{sample}", command)
            counts = json.loads(report.read_text())["read_counts"]
            summary.append({"technology": technology, "sample": sample,
                            "role": "control" if sample == "NegCtrl" else "sample",
                            "raw_pairs": counts["input"], "primer_trimmed_pairs": counts["output"],
                            "retention": counts["output"] / counts["input"] if counts["input"] else 0,
                            "untrimmed_pairs": counts["filtered"]["discard_untrimmed"],
                            "too_short_pairs": counts["filtered"]["too_short"]})
            for direction, path in (("1", out_f), ("2", out_r)):
                trimmed_rows.append({"technology": technology, "sample": sample, "direction": direction,
                                     "path": str(path), "bytes": path.stat().st_size})
            write_tsv(output / "preprocessing_summary.tsv", summary)
        raw_qc.result()
    write_tsv(output / "trimmed_manifest.tsv", trimmed_rows)
    for technology in sorted({row["technology"] for row in rows}):
        sample_map = [{"file_pair": f"{sample}_R?.fastq.gz", "sample_id": sample,
                       "role": "control" if sample == "NegCtrl" else "sample"}
                      for tech, sample in sorted(paired) if tech == technology]
        write_tsv(output / f"{technology}_sample_map.tsv", sample_map)
        mock_input = output / "mock_inputs" / technology
        mock_input.mkdir(parents=True)
        for row in trimmed_rows:
            if row["technology"] == technology and row["sample"] != "NegCtrl":
                (mock_input / Path(row["path"]).name).symlink_to(row["path"])

    with ThreadPoolExecutor(max_workers=1) as pool:
        trimmed_qc = pool.submit(fastqc, "trimmed", trimmed_rows)
        run("trimmed_stats", ["seqkit", "stats", "-a", "-T", "-j", "2", *[row["path"] for row in trimmed_rows]], output / "trimmed_stats.tsv")
        trimmed_qc.result()
    # Exact prefix audit after trimming; diagnostic only, not another filter.
    symbols = {"N": "[ACGT]", "W": "[AT]", "H": "[ACT]", "V": "[ACG]"}
    patterns = [re.compile("^" + "".join(symbols.get(b, b) for b in primer)) for primer in (forward, reverse)]
    residual = []
    for row in trimmed_rows:
        n, hits = 0, 0
        with gzip.open(row["path"], "rt") as handle:
            for _ in range(5000):
                if not handle.readline():
                    break
                sequence = handle.readline().strip()
                handle.readline()
                handle.readline()
                n += 1
                hits += bool(patterns[int(row["direction"]) - 1].match(sequence))
        residual.append({"technology": row["technology"], "sample": row["sample"],
                         "direction": row["direction"], "sampled_reads": n, "residual_exact_primer_prefix": hits})
    write_tsv(output / "residual_primer_audit.tsv", residual)
    provenance.update(finished=time.time(), status="complete")
    (output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"Completed common QC and primer preprocessing: {output}", flush=True)


if __name__ == "__main__":
    main()
