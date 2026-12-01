from pathlib import Path
import json
import pytest

from almaviva.cli import main


@pytest.fixture(autouse=True)
def isolate_default_pdf_output(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def test_empirical_mode_reports_joint_retention_and_contract(tmp_path, capsys):
    read = "@pair1\n" + "ACGT" * 25 + "\n+\n" + "I" * 100 + "\n"
    for direction in (1, 2):
        (tmp_path / f"sample_R{direction}.fastq").write_text(read)
    main(["recommend", "-i", str(tmp_path), "--retention-model", "empirical",
          "--primers-already-trimmed", "--quality-encoding", "phred33",
          "--forward-trim", "80", "--reverse-trim", "80",
          "--forward-max-ee", "1", "--reverse-max-ee", "1", "-l", "120",
          "--no-plot-report", "--json"])
    result = json.loads(capsys.readouterr().out)
    evaluation = result["evaluation"]
    assert evaluation["estimated_retention"] == evaluation["effective_retention"] == 1
    assert evaluation["retention_diagnostics"]["sampled_pairs"] == 1
    assert evaluation["retention_diagnostics"]["filter_contract"]["rm.phix"] is False
    assert all(r["diagnostics"]["retention"]["model"] == "empirical_paired_v1"
               for r in result["recommendations"])


def test_empirical_mode_requires_explicit_preprocessing_contract(tmp_path):
    with pytest.raises(ValueError, match="primers-already-trimmed"):
        main(["recommend", "-i", str(tmp_path), "--retention-model", "empirical"])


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
    assert '"quality_profile_type": "illumina_standard"' in captured.out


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
    assert "estimated post-filter retention" in captured.out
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
    assert '"comparison"' in captured.out
    assert '"rank_if_included"' in captured.out
    assert '"closest_mode"' in captured.out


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


def test_recommend_text_compares_user_parameters_to_recommendations(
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
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "comparison to built-in recommendations" in captured.out
    assert "closest_mode=" in captured.out
    assert "score_delta_vs_best=" in captured.out


def test_diagnose_can_override_quality_profile_type(tmp_path: Path, capsys) -> None:
    (tmp_path / "sample_R1.fastq").write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text("@r2\nTGCA\n+\nIIII\n", encoding="utf-8")

    exit_code = main(
        [
            "diagnose",
            "-i",
            str(tmp_path),
            "--quality-profile-type",
            "aviti",
            "--json",
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert '"quality_profile_type": "aviti"' in captured.out


def test_recommend_can_write_plot_report(tmp_path: Path, capsys) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")
    output_path = tmp_path / "report.pdf"

    exit_code = main(
        [
            "recommend",
            "-i",
            str(tmp_path),
            "-l",
            "372",
            "--plot-report",
            str(output_path),
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "Recommendations" in captured.out
    assert output_path.exists()
    assert output_path.stat().st_size > 0


def test_recommend_writes_default_plot_report(tmp_path: Path, capsys, monkeypatch) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")
    monkeypatch.chdir(tmp_path)

    exit_code = main(
        [
            "recommend",
            "-i",
            str(tmp_path),
            "-l",
            "372",
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "Recommendations" in captured.out
    output_path = tmp_path / "almaviva_report.pdf"
    assert output_path.exists()
    assert output_path.stat().st_size > 0


def test_recommend_can_disable_default_plot_report(tmp_path: Path, capsys, monkeypatch) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")
    monkeypatch.chdir(tmp_path)

    exit_code = main(
        [
            "recommend",
            "-i",
            str(tmp_path),
            "-l",
            "372",
            "--no-plot-report",
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "Recommendations" in captured.out
    assert not (tmp_path / "almaviva_report.pdf").exists()


def test_recommend_can_write_plot_report_with_custom_repository_links(
    tmp_path: Path, capsys
) -> None:
    read = "@r1\n" + ("A" * 301) + "\n+\n" + ("I" * 301) + "\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")
    output_path = tmp_path / "report_with_links.pdf"

    exit_code = main(
        [
            "recommend",
            "-i",
            str(tmp_path),
            "-l",
            "372",
            "--plot-report",
            str(output_path),
            "--almaviva-url",
            "https://github.com/EBosi/almaviva",
            "--ampwrap-url",
            "https://github.com/example/ampwrap",
        ]
    )

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "Recommendations" in captured.out
    assert output_path.exists()
    assert output_path.stat().st_size > 0
