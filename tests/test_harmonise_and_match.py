"""Dry-matter conversion, derived USDA components and the rule matcher, on tiny hand-made tables."""
import pandas as pd

from flourblend import harmonise, match
from flourblend.config import SOURCE_SR, SOURCE_WAFCT


def _row(source, food_id, tagname, value, unit="g"):
    return {"source": source, "food_id": food_id, "tagname": tagname, "value": value, "unit": unit,
            "is_trace": False, "is_lower_quality": False, "bracket_may_mean": "",
            "derivation": "reported", "value_raw": str(value)}


def test_dry_matter_divides_by_the_dry_fraction():
    long = pd.DataFrame([_row(SOURCE_WAFCT, "x", "WATER", 75.0), _row(SOURCE_WAFCT, "x", "PROTCNT", 2.0)])
    out = harmonise.add_dry_matter(long).set_index("tagname")
    assert out.loc["PROTCNT", "value_dm"] == 8.0        # 2 g in 25 g of dry matter
    assert pd.isna(out.loc["WATER", "value_dm"])


def test_usda_available_carbohydrate_and_energy():
    rows = [_row(SOURCE_SR, "1", tag, value) for tag, value in
            {"WATER": 12.0, "PROTCNT": 10.0, "FAT": 1.0, "ASH": 0.5, "CHOCDF": 76.5, "FIBTG": 2.5}.items()]
    out = harmonise.add_derived(pd.DataFrame(rows)).set_index("tagname")["value"]
    assert out["CHOAVLDF"] == 74.0                       # 76.5 - 2.5
    assert out["ENERC_KCAL"] == 350.0                    # 10*4 + 1*9 + 74*4 + 2.5*2


def test_scientific_name_pattern_is_anchored_at_the_genus():
    foods = pd.DataFrame([
        {"food_id": "a", "food_name": "Papaya, fruit, ripe, raw", "scientific_name": "Carica papaya",
         "group_code": "05", "state": "raw"},
        {"food_id": "b", "food_name": "Fig, raw", "scientific_name": "Ficus carica",
         "group_code": "05", "state": "raw"},
    ])
    rules = pd.DataFrame([{"group": "05", "sci_pattern": "Carica", "name_pattern": ".",
                           "usda_source": "sr_legacy", "usda_description": "Papayas, raw",
                           "quality": "A", "note": "", "usda_food_id": "169926"}])
    out = match.apply_rules(foods, rules).set_index("wafct_food_id")["match_quality"]
    assert out["a"] == "A" and out["b"] == "none"
