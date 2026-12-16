"""Spot checks of the processed tables against values read by eye from the FAO workbook.

These need the pipeline to have run. They are skipped when data/processed is absent.
"""
import pandas as pd
import pytest

from flourblend.config import PROCESSED, SOURCE_WAFCT

pytestmark = pytest.mark.skipif(not (PROCESSED / "composition_long.csv").exists(),
                                reason="run python -m flourblend.pipeline first")


@pytest.fixture(scope="module")
def long():
    table = pd.read_csv(PROCESSED / "composition_long.csv", dtype={"food_id": str}, keep_default_na=False,
                        na_values=[""])
    return table.set_index(["source", "food_id", "tagname"])


def test_counts(long):
    wafct = long.xs(SOURCE_WAFCT, level="source")
    assert wafct.index.get_level_values("food_id").nunique() == 1028
    assert wafct.index.get_level_values("tagname").nunique() == 53


def test_sodium_tagname_survives(long):
    assert (SOURCE_WAFCT, "01_043", "NA") in long.index


def test_african_star_apple_row(long):
    star = long.loc[(SOURCE_WAFCT, "05_053")]
    assert star.loc["WATER", "value"] == 70.7
    assert star.loc["VITC", "value"] == 127
    assert star.loc["FIBTG", "value"] == 3.1 and bool(star.loc["FIBTG", "is_lower_quality"])
    assert star.loc["PHYTCPP", "value"] == 275 and bool(star.loc["PHYTCPP", "is_lower_quality"])


def test_wheat_flour_and_pearl_millet(long):
    assert long.loc[(SOURCE_WAFCT, "01_043", "PHYTCPP"), "value"] == 123
    assert long.loc[(SOURCE_WAFCT, "01_017", "FIBTG"), "value"] == 9.0
    # dry matter: 9.0 g fibre in (100 - 9.4) g of dry matter
    assert abs(long.loc[(SOURCE_WAFCT, "01_017", "FIBTG"), "value_dm"] - 9.0 / 0.906) < 1e-9


def test_checks_that_must_pass():
    summary = pd.read_csv(PROCESSED / "validation_summary.csv")
    assert (summary.loc[summary["level"] == "must_pass", "n_flagged"] == 0).all()


def test_every_candidate_has_a_match_decision():
    matches = pd.read_csv(PROCESSED / "food_match_table.csv", keep_default_na=False)
    assert len(matches) == 221
    assert set(matches["match_quality"]) <= {"A", "B", "C", "none"}
    assert (matches["note"] != "").all() or (matches.loc[matches["match_quality"] != "A", "note"] != "").all()
