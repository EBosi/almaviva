from almaviva.models import DatasetProfile
from almaviva.scoring import make_stub_recommendations, score_candidate


def test_score_candidate_rewards_retention_and_overlap() -> None:
    strong = score_candidate(
        estimated_retention=0.90,
        forward_max_expected_error=1.0,
        reverse_max_expected_error=1.0,
        estimated_overlap=30,
        minimum_overlap=20,
    )
    weak = score_candidate(
        estimated_retention=0.70,
        forward_max_expected_error=3.0,
        reverse_max_expected_error=3.0,
        estimated_overlap=20,
        minimum_overlap=20,
    )
    assert strong > weak


def test_stub_recommendations_are_sorted_descending() -> None:
    profile = DatasetProfile(
        sample_count=1,
        forward_read_count=1,
        reverse_read_count=1,
        paired=True,
        read_length_min=0,
        read_length_max=0,
    )
    recommendations = make_stub_recommendations(profile, minimum_overlap=20)
    scores = [item.score for item in recommendations]
    assert scores == sorted(scores, reverse=True)
