import csv
import itertools
from pathlib import Path
import shutil
import subprocess

import pytest

from almaviva.retention import PairedRetentionEstimator


def write_pairs(directory, pairs):
    directory.mkdir(exist_ok=True)
    for direction in (0, 1):
        text = "".join(f"@pair{i}/{direction + 1}\n{pair[direction][0]}\n+\n{pair[direction][1]}\n"
                       for i, pair in enumerate(pairs))
        (directory / f"sample_R{direction + 1}.fastq").write_text(text)


def test_retention_uses_joint_pairs_not_product_of_marginals(tmp_path):
    good = ("A" * 30, "I" * 30)
    poor = ("A" * 30, "+" * 30)
    write_pairs(tmp_path, [(good, poor), (poor, good)])
    estimator = PairedRetentionEstimator.from_directory(tmp_path)
    strict = estimator.estimate(30, 30, 0.1, 0.1)
    assert strict["retained_pairs"] == 0
    values = [estimator.estimate(30, 30, ee, ee)["fraction"] for ee in (0, 0.1, 1, 4)]
    assert values == sorted(values)
    assert values[-1] == 1


def test_pair_mismatch_is_rejected(tmp_path):
    good = ("A" * 30, "I" * 30)
    write_pairs(tmp_path, [(good, good)])
    reverse = tmp_path / "sample_R2.fastq"
    reverse.write_text(reverse.read_text().replace("pair0", "other"))
    with pytest.raises(ValueError, match="Unmatched"):
        PairedRetentionEstimator.from_directory(tmp_path)


def test_reservoir_is_reproducible_and_scans_all_records(tmp_path):
    pairs = [(("A" * 30, chr(33 + i % 40) * 30), ("C" * 30, "I" * 30)) for i in range(100)]
    write_pairs(tmp_path, pairs)
    a = PairedRetentionEstimator.from_directory(tmp_path, sample_pairs=10, sampling="reservoir", seed=42)
    b = PairedRetentionEstimator.from_directory(tmp_path, sample_pairs=10, sampling="reservoir", seed=42)
    assert a.samples == b.samples
    assert list(a.scanned_pairs.values()) == [100]
    assert a.estimate(30, 30, 1, 1)["sampled_pairs"] == 10


def test_encoding_is_explicit_and_zero_retention_is_allowed(tmp_path):
    # ASCII h is Q40 in Phred64, not Q71.
    read = ("A" * 30, "h" * 30)
    write_pairs(tmp_path, [(read, read)])
    estimator = PairedRetentionEstimator.from_directory(tmp_path, encoding="phred64")
    assert estimator.estimate(30, 30, 0.001, 0.001)["fraction"] == 0
    assert estimator.estimate(30, 30, 0.01, 0.01)["fraction"] == 1
    assert estimator.estimate(31, 30, 1, 1)["fraction"] == 0


def test_matches_dada2_filter_on_known_boundary_cases(tmp_path):
    rscript = shutil.which("Rscript")
    if not rscript:
        pytest.skip("Optional DADA2 integration test: Rscript unavailable")
    available = subprocess.run([rscript, "-e", 'quit(status=if(requireNamespace("dada2", quietly=TRUE)) 0 else 1)'],
                               capture_output=True)
    if available.returncode:
        pytest.skip("Optional DADA2 integration test: dada2 unavailable")
    good = ("ACGT" * 10, "I" * 40)
    variants = [good, ("A" * 40, "+" * 40), ("A" * 40, "I" * 19 + "#" + "I" * 20),
                ("A" * 40, "I" * 20 + "#" + "I" * 19), ("A" * 19, "I" * 19),
                ("A" * 19 + "N" + "A" * 20, "I" * 40),
                ("A" * 20 + "R" + "A" * 19, "I" * 40),
                ("A" * 40, "!" + "I" * 39)]
    write_pairs(tmp_path, list(itertools.product(variants, repeat=2)))
    estimator = PairedRetentionEstimator.from_directory(tmp_path)
    configurations = [(f, r, ef, er) for f, r in ((20, 20), (30, 20), (40, 40), (41, 30))
                      for ef, er in ((0.01, 0.01), (1, 2), (5, 5))]
    params = tmp_path / "params.tsv"
    with params.open("w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["f", "r", "ef", "er"])
        writer.writerows(configurations)
    script = tmp_path / "check.R"
    script.write_text('''suppressPackageStartupMessages(library(dada2))
args <- commandArgs(TRUE)
setwd(args[1])
p <- read.delim("params.tsv")
counts <- integer(nrow(p))
for(i in seq_len(nrow(p))) {
  stats <- suppressWarnings(filterAndTrim("sample_R1.fastq", "out_R1.fastq",
    "sample_R2.fastq", "out_R2.fastq", truncLen=c(p$f[i], p$r[i]),
    maxEE=c(p$ef[i], p$er[i]), truncQ=2, maxN=0, minLen=20, trimLeft=0,
    rm.phix=FALSE, rm.lowcomplex=0, multithread=FALSE, OMP=FALSE,
    compress=FALSE, qualityType="FastqQuality"))
  counts[i] <- stats[1, "reads.out"]
}
writeLines(as.character(counts), "counts.txt")
''')
    result = subprocess.run([rscript, str(script), str(tmp_path)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    actual = [int(value) for value in (tmp_path / "counts.txt").read_text().split()]
    predicted = [estimator.estimate(*params)["retained_pairs"] for params in configurations]
    assert predicted == actual
