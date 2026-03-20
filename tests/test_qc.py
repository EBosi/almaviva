from pathlib import Path

from almaviva.qc import infer_profile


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
