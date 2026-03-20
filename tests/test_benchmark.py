from pathlib import Path

from almaviva.cli import main


def test_benchmark_text_output(tmp_path: Path, capsys) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")

    exit_code = main(["benchmark", "-i", str(tmp_path), "-l", "372"])

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "Benchmark summary" in captured.out
    assert "Winner" in captured.out
    assert "Baseline" in captured.out
    assert "Delta vs baseline" in captured.out


def test_benchmark_json_output(tmp_path: Path, capsys) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")

    exit_code = main(["benchmark", "-i", str(tmp_path), "-l", "372", "--json"])

    captured = capsys.readouterr()
    assert exit_code == 0
    assert '"winner"' in captured.out
    assert '"baseline"' in captured.out
    assert '"score_delta_vs_baseline"' in captured.out


def test_benchmark_can_ingest_dada2_csv(tmp_path: Path, capsys) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")
    (tmp_path / "dada2_results.csv").write_text(
        (
            "source_tool,forward_trim,reverse_trim,forward_max_ee,reverse_max_ee,input_reads,nonchim_reads,asvs\n"
            "figaro,240,190,2.0,2.0,100000,64000,18\n"
            "almaviva,257,197,1.0,0.8,100000,71000,24\n"
        ),
        encoding="utf-8",
    )

    exit_code = main(
        [
            "benchmark",
            "-i",
            str(tmp_path),
            "-l",
            "372",
            "--dada2-results",
            str(tmp_path / "dada2_results.csv"),
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "DADA2 benchmark" in captured.out
    assert "best observed by tool" in captured.out
    assert "almaviva: observed_score=" in captured.out
    assert "figaro: observed_score=" in captured.out
    assert "baseline observed" in captured.out
    assert "source:" in captured.out


def test_benchmark_can_compute_truth_metrics(tmp_path: Path, capsys) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")
    (tmp_path / "dada2_results.tsv").write_text(
        (
            "forward_trim\treverse_trim\tforward_max_ee\treverse_max_ee\tinput_reads\tnonchim_reads\tasvs\n"
            "240\t190\t2.0\t2.0\t100000\t64000\t2\n"
            "284\t279\t1.2\t1.2\t100000\t71000\t3\n"
        ),
        encoding="utf-8",
    )
    (tmp_path / "dada2_asvs.tsv").write_text(
        (
            "forward_trim\treverse_trim\tforward_max_ee\treverse_max_ee\tsequence\tabundance\n"
            "240\t190\t2.0\t2.0\tAAAA\t50\n"
            "240\t190\t2.0\t2.0\tCCCC\t25\n"
            "284\t279\t1.2\t1.2\tAAAA\t50\n"
            "284\t279\t1.2\t1.2\tGGGG\t25\n"
            "284\t279\t1.2\t1.2\tTTTT\t10\n"
        ),
        encoding="utf-8",
    )
    (tmp_path / "ground_truth.tsv").write_text(
        "sequence\nAAAA\nTTTT\n",
        encoding="utf-8",
    )

    exit_code = main(
        [
            "benchmark",
            "-i",
            str(tmp_path),
            "-l",
            "372",
            "--dada2-results",
            str(tmp_path / "dada2_results.tsv"),
            "--dada2-asvs",
            str(tmp_path / "dada2_asvs.tsv"),
            "--ground-truth",
            str(tmp_path / "ground_truth.tsv"),
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "ground truth:" in captured.out
    assert "best truth recommendation:" in captured.out
    assert "truth metrics: TP=" in captured.out
    assert "baseline truth:" in captured.out


def test_benchmark_can_read_ground_truth_fasta(tmp_path: Path, capsys) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")
    (tmp_path / "dada2_results.tsv").write_text(
        (
            "forward_trim\treverse_trim\tforward_max_ee\treverse_max_ee\tinput_reads\tnonchim_reads\tasvs\n"
            "284\t279\t1.2\t1.2\t100000\t71000\t2\n"
        ),
        encoding="utf-8",
    )
    (tmp_path / "dada2_asvs.tsv").write_text(
        (
            "forward_trim\treverse_trim\tforward_max_ee\treverse_max_ee\tsequence\tabundance\n"
            "284\t279\t1.2\t1.2\tAAAA\t50\n"
            "284\t279\t1.2\t1.2\tTTTT\t25\n"
        ),
        encoding="utf-8",
    )
    (tmp_path / "ground_truth.fasta").write_text(
        ">asv1\nAAAA\n>asv2\nTTTT\n",
        encoding="utf-8",
    )

    exit_code = main(
        [
            "benchmark",
            "-i",
            str(tmp_path),
            "-l",
            "372",
            "--dada2-results",
            str(tmp_path / "dada2_results.tsv"),
            "--dada2-asvs",
            str(tmp_path / "dada2_asvs.tsv"),
            "--ground-truth",
            str(tmp_path / "ground_truth.fasta"),
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "expected_asvs=2" in captured.out
    assert "F1=1.0" in captured.out
