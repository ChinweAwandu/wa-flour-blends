"""Stage 3: each index against a hand calculation, then the real outputs."""
import numpy as np
import pandas as pd
import pytest

from flourblend import nutrition as nu
from flourblend.config import PROCESSED


def test_molar_ratio_by_hand():
    # wheat flour in WAFCT: phytate 123 mg, iron 2.0 mg, zinc 0.50 mg per 100 g
    assert abs(nu.molar_ratio(123, 2.0, "PHYTCPP", "FE") - (123 / 660.04) / (2.0 / 55.845)) < 1e-12
    assert round(nu.molar_ratio(123, 2.0, "PHYTCPP", "FE"), 2) == 5.20
    assert round(nu.molar_ratio(123, 0.50, "PHYTCPP", "ZN"), 2) == 24.37


def test_molar_ratio_does_not_depend_on_the_weight_basis():
    fresh = nu.molar_ratio(123, 2.0, "PHYTCPP", "FE")
    dry = nu.molar_ratio(123 / 0.878, 2.0 / 0.878, "PHYTCPP", "FE")
    assert abs(fresh - dry) < 1e-12


def test_bands_include_their_upper_limit_and_keep_missing_apart():
    bands = nu.classify(np.array([0.39, 0.4, 1.0, 1.01, np.nan]), (0.4, 1.0), ["low", "mid", "high"])
    assert list(bands) == ["low", "mid", "mid", "high", "no phytate value"]


def toy_profile(lys):
    """A protein that meets the adult pattern exactly except for lysine."""
    row = dict(nu.SCORING_PATTERNS["older_child_adult"])
    row["LYS"] = lys
    return pd.DataFrame([row], index=["x"])


def test_amino_acid_score_is_the_lowest_ratio():
    score = nu.amino_acid_score(toy_profile(24.0)).loc["x"]
    assert score["score"] == 0.5 and score["limiting"] == "LYS"


def test_scoring_patterns_as_published():
    assert nu.SCORING_PATTERNS["older_child_adult"]["LYS"] == 48
    assert nu.SCORING_PATTERNS["child_6mo_3y"]["LYS"] == 57
    assert nu.SCORING_PATTERNS["older_child_adult"]["TRP"] == 6.6


def toy_inputs():
    ref = pd.Series(nu.SCORING_PATTERNS["older_child_adult"])
    cereal = (ref * 10).to_dict() | {"LYS": 24.0 * 10, "PROTCNT": 10.0}       # lysine at half the pattern
    pulse = (ref * 20).to_dict() | {"LYS": 96.0 * 20, "PROTCNT": 20.0}        # lysine at twice the pattern
    for food in (cereal, pulse):
        food.update({"FIBTG": 5.0, "FE": 3.0, "ZN": 2.0, "PHYTCPP": 300.0, "VITC": 0.0, "FAT": 2.0, "ENERC_KCAL": 350.0})
    return pd.DataFrame([cereal, pulse], index=["cereal", "pulse"])


def test_share_for_score_solves_the_linear_condition_exactly():
    inputs = toy_inputs()
    # lysine balance: (1-s)(240 - 480) + s(1920 - 960) = 0  ->  s = 240 / 1200 = 0.2
    s = nu.share_for_score(inputs, "cereal", "pulse")
    assert abs(s - 0.2) < 1e-12
    assert abs(nu.blend(inputs, {"cereal": 1 - s, "pulse": s})["aas"] - 1.0) < 1e-12


def test_blend_sums_by_share_and_rejects_bad_shares():
    inputs = toy_inputs()
    mixed = nu.blend(inputs, {"cereal": 0.75, "pulse": 0.25})
    assert mixed["PROTCNT"] == 0.75 * 10 + 0.25 * 20
    with pytest.raises(ValueError):
        nu.blend(inputs, {"cereal": 0.7, "pulse": 0.2})


def test_nutrient_density_of_a_food_that_matches_the_reference_day():
    # 2000 kcal of this food would supply exactly 50 g protein, 25 g fibre, 22 mg iron, 14 mg zinc
    food = pd.DataFrame([{"PROTCNT": 2.5, "FIBTG": 1.25, "FE": 1.1, "ZN": 0.7, "ENERC_KCAL": 100.0}])
    out = nu.nutrient_density(food).iloc[0]
    assert abs(out["NDS4"] - 5.0) < 1e-12 and abs(out["NDS4_relative_to_energy"] - 1.0) < 1e-12


needs_data = pytest.mark.skipif(not (PROCESSED / "stage2_species_shortlist.csv").exists(),
                                reason="run the pipeline and python -m flourblend.explore first")


@pytest.fixture(scope="module")
def result():
    return nu.analyse()


@needs_data
def test_wheat_flour_indices(result):
    wheat = result["indices"].set_index("food_id").loc["01_043"]
    assert round(wheat["phytate_fe_molar"], 2) == 5.20
    assert wheat["limiting_older_child_adult"] == "LYS"
    assert 0.40 < wheat["aas_older_child_adult"] < 0.50


@needs_data
def test_no_amino_acid_score_without_a_complete_profile(result):
    ix = result["indices"].set_index("food_id")
    for food in ("05_053", "03_042", "05_044"):          # star apple, locust bean, shea: no USDA match
        assert np.isnan(ix.loc[food, "aas_older_child_adult"])


@needs_data
def test_pulses_reach_a_score_of_one_with_wheat_and_oilseeds_do_not(result):
    pairs = result["pairs"].set_index(["base", "partner"])
    assert 0 < pairs.loc[("01_043", "03_008"), "share_for_aas_1"] < 0.40
    assert np.isnan(pairs.loc[("01_043", "06_015"), "share_for_aas_1"])
