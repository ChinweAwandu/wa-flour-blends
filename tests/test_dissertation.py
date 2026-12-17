"""Stage 5: the dissertation's numbers as transcribed, and the forward model's bookkeeping."""
import pandas as pd
import pytest

from flourblend import dissertation as D
from flourblend.config import PROCESSED, REFERENCE

MEASURED = REFERENCE / "dissertation_measured.csv"
RECIPE = REFERENCE / "dissertation_recipe.csv"


@pytest.fixture(scope="module")
def measured():
    return pd.read_csv(MEASURED, keep_default_na=False)


@pytest.fixture(scope="module")
def recipe():
    return pd.read_csv(RECIPE, keep_default_na=False)


def test_every_analyte_has_five_biscuits(measured):
    counts = measured.groupby("analyte")["sample"].apply(lambda s: sorted(s))
    assert all(v == D.SAMPLES for v in counts)
    assert measured["analyte"].nunique() == 24


def test_brief_numbers_match_the_dissertation(measured):
    """The three trends quoted in the brief, as read from Tables 4.4, 4.5 and 4.8."""
    get = lambda a, s: measured[(measured["analyte"] == a) & (measured["sample"] == s)]["mean"].iloc[0]
    assert (get("Crude fibre (%)", "A"), get("Crude fibre (%)", "E")) == (2.44, 3.23)
    assert (get("Vitamin C (mg/100g)", "A"), get("Vitamin C (mg/100g)", "E")) == (60.33, 78.67)
    assert (get("Phytic acid (mg/100g)", "A"), get("Phytic acid (mg/100g)", "E")) == (11.42, 9.67)


def test_recipe_substitutes_wheat_4_to_1(recipe):
    g = recipe.pivot(index="key", columns="sample", values="amount")
    assert (g.loc[["wheat_flour", "millet_flour", "star_apple_flour"]].sum() == 200).all()
    replaced = g.loc["millet_flour"] + g.loc["star_apple_flour"]
    assert list(replaced / 200 * 100) == [D.SUBSTITUTION[s] for s in D.SAMPLES]
    assert (g.loc["millet_flour", "B":] == 4 * g.loc["star_apple_flour", "B":]).all()
    # everything that is not flour is the same in every batch
    assert (g.drop(index=["wheat_flour", "millet_flour", "star_apple_flour"]).nunique(axis=1) == 1).all()


needs_data = pytest.mark.skipif(not (PROCESSED / "composition_long.csv").exists(),
                                reason="run python -m flourblend.pipeline first")


@pytest.fixture(scope="module")
def model(measured, recipe):
    from flourblend.explore import load_stage1
    long = load_stage1()[1]
    return long, measured, recipe


@needs_data
def test_control_does_not_depend_on_the_substitute_flours(model):
    long, measured, recipe = model
    a = D.predict(long, recipe, measured).loc["A"]
    b = D.predict(long, recipe, measured, {"millet_flour": "01_063"}, scale={"star_apple_flour": {"PHYTCPP": 0}}).loc["A"]
    pd.testing.assert_series_equal(a, b)


@needs_data
def test_sodium_is_at_least_what_the_salt_brings(model):
    long, measured, recipe = model
    s = D.sodium_from_recipe(recipe, measured, long)
    assert s["sodium_all_ingredients_mg_per_100g"] > s["sodium_from_salt_mg_per_100g"] > 100


@needs_data
def test_retention_factor_for_vitamin_c_is_applied(model):
    long, measured, recipe = model
    kept = D.predict(long, recipe, measured).loc["E", "VITC"]
    none_lost = D.predict(long, recipe, measured, retention="none").loc["E", "VITC"]
    assert D.retention_factors()["VITC"] == pytest.approx(0.1)
    assert kept == pytest.approx(0.1 * none_lost)


@needs_data
def test_removing_millet_phytate_lowers_the_prediction_and_breakeven_agrees(model):
    long, measured, recipe = model
    full = D.predict(long, recipe, measured)
    none = D.predict(long, recipe, measured, scale={"millet_flour": {"PHYTCPP": 0}})
    assert (none.loc["B":, "PHYTCPP"] < full.loc["B":, "PHYTCPP"]).all()
    b = D.phytate_breakeven(long, recipe, measured)
    assert b["predicted_E_over_A_table"] == pytest.approx(full.loc["E", "PHYTCPP"] / full.loc["A", "PHYTCPP"])
    assert b["predicted_E_over_A_millet_phytate_removed"] == pytest.approx(none.loc["E", "PHYTCPP"] / none.loc["A", "PHYTCPP"])
