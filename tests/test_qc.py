from pathlib import Path

import pytest

from almaviva.qc import infer_profile
from almaviva.quality_profiles import bin_phred33_quality_string


def test_infer_profile_samples_real_short_dataset() -> None:
    data_dir = Path(__file__).parent / "sequences" / "real_short_data_test"

    profile = infer_profile(data_dir, sample_reads=128)

    assert profile.paired is True
    assert profile.pairing_complete is True
    assert profile.sample_count == 2
    assert profile.sample_names == ["Sample1", "Sample2"]
    assert profile.read_length_min == 301
    assert profile.read_length_max == 301
    assert profile.quality_encoding == "phred33"
    assert profile.quality_profile_type == "illumina_standard"
    assert profile.forward_summary is not None
    assert profile.reverse_summary is not None
    assert profile.forward_summary.length_mode == 301
    assert profile.reverse_summary.length_mode == 301
    assert profile.forward_summary.sampled_reads == 256
    assert profile.reverse_summary.sampled_reads == 256
    assert profile.quality_binned is False
    assert profile.forward_summary.quality_value_count > 8
    assert profile.reverse_summary.quality_value_count > 8
    assert profile.forward_summary.mean_quality > 0
    assert profile.reverse_summary.tail_mean_quality > 0
    assert len(profile.forward_summary.cycle_mean_quality) == 301
    assert len(profile.reverse_summary.cycle_mean_quality) == 301
    assert len(profile.forward_summary.cycle_quality_p25) == 301
    assert len(profile.reverse_summary.cycle_quality_p25) == 301
    assert profile.forward_summary.cycle_mean_quality[-1] > profile.reverse_summary.cycle_mean_quality[-1]
    assert profile.forward_summary.cycle_quality_p25[-1] > profile.reverse_summary.cycle_quality_p25[-1]


def test_infer_profile_detects_binned_quality_profile(tmp_path: Path) -> None:
    binned_quality = bin_phred33_quality_string("IICCGG!!")
    read = f"@r1\nACGTACGT\n+\n{binned_quality}\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")

    profile = infer_profile(tmp_path, sample_reads=8)

    assert profile.quality_binned is True
    assert profile.quality_profile_type == "illumina_binned"
    assert profile.forward_summary is not None
    assert set(profile.forward_summary.quality_qscore_values).issubset({2, 12, 23, 37})


def test_infer_profile_detects_aviti_from_filename(tmp_path: Path) -> None:
    read = "@r1\nACGTACGT\n+\nIIIIIIII\n"
    (tmp_path / "run_aviti_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "run_aviti_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")

    profile = infer_profile(tmp_path, sample_reads=8)

    assert profile.quality_profile_type == "aviti"


def test_infer_profile_does_not_treat_single_quality_level_as_binned(tmp_path: Path) -> None:
    read = "@r1\nACGTACGT\n+\nIIIIIIII\n"
    (tmp_path / "sample_R1.fastq").write_text(read, encoding="utf-8")
    (tmp_path / "sample_R2.fastq").write_text(read.replace("@r1", "@r2"), encoding="utf-8")

    profile = infer_profile(tmp_path, sample_reads=8)

    assert profile.quality_binned is False
    assert profile.quality_profile_type == "illumina_standard"


@pytest.mark.parametrize("reverse_name", ["other_R2.fastq", "sample_R2_002.fastq"])
def test_equal_file_counts_do_not_imply_matching_pairs(tmp_path: Path, reverse_name: str) -> None:
    read = "@read\nACGT\n+\nIIII\n"
    (tmp_path / "sample_R1_001.fastq").write_text(read)
    (tmp_path / reverse_name).write_text(read)
    profile = infer_profile(tmp_path)
    assert not profile.pairing_complete
    assert "mismatched_pairs" in {warning.code for warning in profile.warnings}


@pytest.mark.parametrize("read", [
    "read\nACGT\n+\nIIII\n",
    "@read\nACGT\nwrong\nIIII\n",
    "@read\n\n+\n\n",
    "@read\nACGT\n+\nIII \n",
    "@read\nACGT\n+\n",
])
def test_malformed_fastq_is_rejected(tmp_path: Path, read: str) -> None:
    (tmp_path / "sample_R1.fastq").write_text(read)
    with pytest.raises(ValueError, match="Malformed FASTQ"):
        infer_profile(tmp_path)


def test_unrecognized_files_are_reported(tmp_path: Path) -> None:
    read = "@read\nACGT\n+\nIIII\n"
    for name in ("sample_R1.fastq", "sample_R2.fastq", "unknown.fastq"):
        (tmp_path / name).write_text(read)
    profile = infer_profile(tmp_path)
    assert not profile.pairing_complete
    assert "unrecognized_fastq_names" in {warning.code for warning in profile.warnings}


def test_nonpositive_sampling_limit_is_rejected(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="sample_reads"):
        infer_profile(tmp_path, sample_reads=0)
