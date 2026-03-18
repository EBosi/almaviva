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


def test_recommend_text_output(tmp_path: Path, capsys) -> None:
    (tmp_path / "sample_R1.fastq.gz").write_text("", encoding="utf-8")
    (tmp_path / "sample_R2.fastq.gz").write_text("", encoding="utf-8")

    exit_code = main(["recommend", "-i", str(tmp_path)])

    captured = capsys.readouterr()
    assert exit_code == 0
    assert "Recommendations" in captured.out
    assert "balanced" in captured.out

