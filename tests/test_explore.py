"""Stage 2: the building blocks on hand-made data, then the real outputs."""
import numpy as np
import pandas as pd
import pytest

from flourblend import explore
from flourblend.config import PROCESSED


def two_blobs(n=30, gap=8.0, seed=0):
    """Two clearly separated groups of points in three dimensions."""
    rng = np.random.default_rng(seed)
    low = rng.normal(1.0, 0.2, (n, 3))
    high = rng.normal(1.0 + gap, 0.2, (n, 3))
    return pd.DataFrame(np.abs(np.vstack([low, high])), columns=["A", "B", "C"])


def test_standardise_gives_mean_zero_and_sd_one():
    Z = explore.standardise(two_blobs())
    assert np.allclose(Z.mean(), 0) and np.allclose(Z.std(ddof=1), 1)


def test_log_offset_keeps_zero_finite():
    X = pd.DataFrame({"A": [0.0, 2.0, 8.0]})
    offsets = explore.log_offsets(X)
    assert offsets["A"] == 1.0                              # half the smallest positive value
    assert np.isfinite(explore.standardise(X, offsets)).all().all()


def test_well_separated_groups_are_stable():
    X = two_blobs()
    stability, _ = explore.bootstrap_stability(X, [2], explore.log_offsets(X), n_boot=50)
    assert stability["mean_jaccard"].min() > 0.95


def test_choose_k_takes_the_largest_k_whose_clusters_are_all_stable():
    table = pd.DataFrame({"k": [2, 3, 4], "min_jaccard": [0.90, 0.80, 0.50]})
    assert explore.choose_k(table) == 3
    none_stable = pd.DataFrame({"k": [2, 3], "min_jaccard": [0.70, 0.40]})
    assert explore.choose_k(none_stable) == 2               # falls back to the least unstable


def test_cluster_names_follow_the_ordering_variable():
    labels = explore.name_clusters([7, 7, 3, 3], ["a", "b", "c", "d"],
                                   pd.Series([5.0, 6.0, -1.0, -2.0], index=["a", "b", "c", "d"]))
    assert labels["c"] == "C1" and labels["a"] == "C2"


needs_data = pytest.mark.skipif(not (PROCESSED / "composition_long.csv").exists(),
                                reason="run python -m flourblend.pipeline first")


@pytest.fixture(scope="module")
def result():
    return explore.analyse(n_boot=30)


@needs_data
def test_matrix_has_no_blanks_and_no_calculated_columns(result):
    X = result["X"]
    assert not X.isna().any().any()
    assert not set(X.columns) & set(explore.DERIVED_OR_REDUNDANT)
    assert X.shape == (157, 18)


@needs_data
def test_variance_shares_sum_to_one(result):
    assert abs(result["variance"]["share_of_variance"].sum() - 1.0) < 1e-9


@needs_data
def test_quality_flags_stay_with_their_own_food(result):
    records = result["all_records"].set_index("food_id")
    assert records.loc["01_032", "lower_quality_values"] == "PHYTCPP"     # bracketed phytate in the workbook
    assert records.loc["01_017", "lower_quality_values"] == ""
    assert "FIBTG" in records.loc["05_053", "lower_quality_values"]


@needs_data
def test_shortlist_rules(result):
    species = result["species"]
    short = species[species["shortlisted"]]
    assert not species["scientific_name"].str.startswith("Triticum").any()        # wheat is the base
    assert species["scientific_name"].is_unique                                    # one record per species
    ranked = short[short["why"].str.startswith("top")]
    assert ranked["passes_screens"].all()
    assert (ranked.groupby("category").size() <= explore.PER_CATEGORY).all()
    for name in explore.DISSERTATION_SPECIES:
        assert short["scientific_name"].str.startswith(name).any()
