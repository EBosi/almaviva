from pathlib import Path

from almaviva.cli import main


def test_diagnose_json_output(tmp_path: Path, capsys) -> None:
    (tmp_path / "sample_R1.fastq").write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text("@r2\nTGCA\n+\nIIII\n", encoding="utf-8")

    exit_code = main(["diagnose", "-i", str(tmp_path), "--json"])

    captured = capsys.readouterr()
    assert exit_code == 0
    assert '"paired": true' in captured.out
    assert '"forward_read_count": 1' in captured.out
    assert '"read_length_min": 4' in captured.out
    assert '"quality_encoding": "phred33"' in captured.out


def test_diagnose_text_includes_assay_context(tmp_path: Path, capsys) -> None:
    (tmp_path / "sample_R1.fastq").write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text("@r2\nTGCA\n+\nIIII\n", encoding="utf-8")

    exit_code = main(
        [
            "diagnose",
            "-i",
            str(tmp_path),
            "-a",
            "GTGYCAGCMGCCGCGGTAA",
            "-A",
            "CCGYCAATTYMTTTRAGTTT",
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "Assay context" in captured.out
    assert "GTGYCAGCMGCCGCGGTAA" in captured.out
    assert "CCGYCAATTYMTTTRAGTTT" in captured.out


def test_recommend_text_output(tmp_path: Path, capsys) -> None:
    (tmp_path / "sample_R1.fastq.gz").write_text("", encoding="utf-8")
    (tmp_path / "sample_R2.fastq.gz").write_text("", encoding="utf-8")

    exit_code = main(["recommend", "-i", str(tmp_path)])

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "Recommendations" in captured.out
    assert "balanced" in captured.out
    assert "length retention" in captured.out
    assert "effective retention" in captured.out
    assert "conservative EE proxy" in captured.out
    assert "score breakdown" in captured.out


def test_recommend_json_includes_evaluation_when_parameters_are_provided(
    tmp_path: Path, capsys
) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")

    exit_code = main(
        [
            "recommend",
            "-i",
            str(tmp_path),
            "--forward-trim",
            "240",
            "--reverse-trim",
            "190",
            "--forward-max-ee",
            "2.0",
            "--reverse-max-ee",
            "2.0",
            "--minimum-overlap",
            "20",
            "-l",
            "372",
            "--json",
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert '"evaluation"' in captured.out
    assert '"estimated_overlap": 58' in captured.out
    assert '"effective_retention"' in captured.out
    assert '"retention_score_component"' in captured.out


def test_recommend_json_includes_structured_recommendation_diagnostics(
    tmp_path: Path, capsys
) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")

    exit_code = main(
        [
            "recommend",
            "-i",
            str(tmp_path),
            "-l",
            "372",
            "--json",
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert '"diagnostics"' in captured.out
    assert '"overlap_margin"' in captured.out
    assert '"forward_expected_error_proxy"' in captured.out
