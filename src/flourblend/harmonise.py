"""Make the two sources comparable: same carbohydrate and energy definitions,
and a dry-matter basis for comparing foods with different moisture.
"""
import pandas as pd

from .config import SOURCE_WAFCT

# Metabolisable energy conversion factors, WAFCT 2019 User Guide, Table 5
# (general Atwater factors including dietary fibre, as INFOODS recommends).
ENERGY_FACTORS = {
    #            kcal/g  kJ/g
    "PROTCNT":  (4, 17),
    "FAT":      (9, 37),
    "CHOAVLDF": (4, 17),
    "FIBTG":    (2, 8),
    "ALC":      (7, 29),
}

# Sum of proximate components as defined by WAFCT (sheet 02, tagname SOP).
PROXIMATES = ["WATER", "PROTCNT", "FAT", "CHOAVLDF", "FIBTG", "ALC", "ASH"]


def wide(long, column="value"):
    """Pivot the long table to one row per food, one column per tagname."""
    return long.pivot(index=["source", "food_id"], columns="tagname", values=column)


def _derived_rows(series, tagname, unit, note):
    series = series.dropna()
    frame = series.rename("value").reset_index()
    frame["tagname"], frame["unit"] = tagname, unit
    frame["is_trace"], frame["is_lower_quality"], frame["bracket_may_mean"] = False, False, ""
    frame["derivation"], frame["value_raw"] = note, ""
    return frame


def add_derived(long):
    """Add components USDA does not report in the WAFCT form.

    USDA gives total carbohydrate by difference (CHOCDF), which includes fibre.
    WAFCT gives available carbohydrate by difference (CHOAVLDF), which does not.
    So for USDA foods:   CHOAVLDF = CHOCDF - FIBTG.

    USDA energy uses food-specific Atwater factors and no fibre term. To compare
    like with like we recalculate energy for USDA foods with the WAFCT factors.
    USDA's published figure stays in the table as ENERC_KCAL_USDA.
    Alcohol is taken as 0 when USDA does not report it (flours, pulses, tubers).
    """
    usda = long[long["source"] != SOURCE_WAFCT]
    table = wide(usda)
    new = []
    if {"CHOCDF", "FIBTG"} <= set(table.columns):
        available = (table["CHOCDF"] - table["FIBTG"]).round(2)
        new.append(_derived_rows(available, "CHOAVLDF", "g", "derived: CHOCDF - FIBTG"))
        table["CHOAVLDF"] = available
        alcohol = table["ALC"].fillna(0.0) if "ALC" in table.columns else 0.0
        parts = {"PROTCNT": table["PROTCNT"], "FAT": table["FAT"], "CHOAVLDF": table["CHOAVLDF"],
                 "FIBTG": table["FIBTG"], "ALC": alcohol}
        kcal = sum(parts[tag] * ENERGY_FACTORS[tag][0] for tag in parts)
        kj = sum(parts[tag] * ENERGY_FACTORS[tag][1] for tag in parts)
        note = "derived: WAFCT Table 5 energy factors"
        new.append(_derived_rows(kcal.round(0), "ENERC_KCAL", "kcal", note))
        new.append(_derived_rows(kj.round(0), "ENERC_KJ", "kJ", note))
    return pd.concat([long] + new, ignore_index=True)


def add_dry_matter(long):
    """Add value_dm: the amount per 100 g of dry matter.

        value_dm = value * 100 / (100 - WATER)

    A flour at 10 g water and a fresh fruit at 70 g water cannot be compared per
    100 g as eaten: the fruit looks poor only because it is mostly water.
    Dividing by the dry fraction removes that. Water itself has no dry-matter value.
    """
    water = long[long["tagname"] == "WATER"].set_index(["source", "food_id"])["value"]
    keys = pd.MultiIndex.from_frame(long[["source", "food_id"]])
    dry_fraction = (100.0 - water.reindex(keys).to_numpy()) / 100.0
    out = long.copy()
    out["value_dm"] = out["value"] / dry_fraction
    out.loc[(out["tagname"] == "WATER") | (dry_fraction <= 0), "value_dm"] = float("nan")
    return out
