"""Read USDA FoodData Central (Foundation Foods and SR Legacy) into tidy form.

FoodData Central stores one row per food x nutrient in food_nutrient.csv, with
amounts per 100 g edible portion. Nutrients are identified by a number
(nutrient_nbr, the old SR "Nutr_No"). USDA's own mapping from that number to an
INFOODS tagname lives in the SR Legacy ASCII file NUTR_DEF.txt, so we take the
tagnames from USDA rather than typing them ourselves.
"""
import zipfile

import pandas as pd

UNIT_NAMES = {"G": "g", "MG": "mg", "UG": "mcg", "KCAL": "kcal", "KJ": "kJ"}


def _read_member(zip_path, member, **kwargs):
    with zipfile.ZipFile(zip_path) as archive:
        matches = [n for n in archive.namelist() if n == member or n.endswith("/" + member)]
        if len(matches) != 1:
            raise FileNotFoundError(f"{member} not found exactly once in {zip_path}")
        with archive.open(matches[0]) as handle:
            return pd.read_csv(handle, **kwargs)


def read_sr_definitions(ascii_zip):
    """Return (nutr_def, food_des) from the SR Legacy ASCII release.

    The ASCII files use ^ between fields and ~ around text. keep_default_na=False
    again protects the sodium tagname "NA".
    """
    options = dict(sep="^", quotechar="~", header=None, encoding="latin-1", dtype=str, keep_default_na=False)
    nutr_def = _read_member(ascii_zip, "NUTR_DEF.txt", **options)
    nutr_def.columns = ["nutrient_nbr", "unit", "usda_tagname", "description", "decimals", "sr_order"]
    food_des = _read_member(ascii_zip, "FOOD_DES.txt", **options).iloc[:, [0, 2, 9]]
    food_des.columns = ["ndb_number", "description", "scientific_name"]
    return nutr_def[["nutrient_nbr", "usda_tagname", "description"]], food_des


def read_fdc_foods(zip_path, data_type, source_label, food_des=None):
    """One row per published food of the given data type."""
    food = _read_member(zip_path, "food.csv", low_memory=False)
    food = food[food["data_type"] == data_type].copy()
    category = _read_member(zip_path, "food_category.csv").rename(
        columns={"id": "food_category_id", "description": "food_group"})
    food = food.merge(category[["food_category_id", "food_group"]], on="food_category_id", how="left")
    food["scientific_name"] = ""
    if food_des is not None:                      # SR Legacy only: scientific names via the NDB number
        link = _read_member(zip_path, "sr_legacy_food.csv")
        link["ndb_number"] = link["NDB_number"].astype(str).str.zfill(5)
        names = link.merge(food_des[["ndb_number", "scientific_name"]], on="ndb_number", how="left")
        food = food.drop(columns="scientific_name").merge(
            names[["fdc_id", "scientific_name"]], on="fdc_id", how="left")
        food["scientific_name"] = food["scientific_name"].fillna("")
    return pd.DataFrame({
        "source": source_label,
        "food_id": food["fdc_id"].astype(str),
        "food_name": food["description"].str.strip(),
        "scientific_name": food["scientific_name"],
        "food_group": food["food_group"].fillna(""),
    })


def tidy_fdc(zip_path, food_ids, source_label, nutr_def, harmonisation):
    """Long table for the chosen foods, with harmonised tagnames and units.

    Only nutrients listed in data/reference/tagname_harmonisation.csv are kept,
    so every USDA value in our table has a documented mapping.
    """
    unknown = set(harmonisation["usda_tagname"]) - set(nutr_def["usda_tagname"])
    if unknown:
        raise ValueError(f"Harmonisation table names tagnames USDA does not define: {sorted(unknown)}")
    nutrient = _read_member(zip_path, "nutrient.csv")
    nutrient = nutrient[nutrient["nutrient_nbr"].notna()].copy()
    nutrient["nutrient_nbr"] = nutrient["nutrient_nbr"].astype(float).astype(int).astype(str)
    nutrient["unit_usda"] = nutrient["unit_name"].str.upper().map(UNIT_NAMES)

    rows = _read_member(zip_path, "food_nutrient.csv", usecols=["fdc_id", "nutrient_id", "amount"])
    rows = rows[rows["fdc_id"].astype(str).isin(set(food_ids)) & rows["amount"].notna()]
    rows = rows.merge(nutrient[["id", "nutrient_nbr", "unit_usda"]], left_on="nutrient_id", right_on="id")
    rows = rows.merge(nutr_def[["nutrient_nbr", "usda_tagname"]], on="nutrient_nbr")
    rows = rows.merge(harmonisation, on="usda_tagname")      # inner join: the whitelist

    wrong_unit = rows[rows["unit_usda"] != rows["unit_from"]]
    if len(wrong_unit):
        raise ValueError(f"Unit differs from the harmonisation table:\n{wrong_unit.drop_duplicates('usda_tagname')}")

    long = pd.DataFrame({
        "source": source_label,
        "food_id": rows["fdc_id"].astype(str),
        "tagname": rows["tagname"],
        "value": rows["amount"] * rows["factor"],
        "unit": rows["unit_to"],
        "is_trace": False,
        "is_lower_quality": False,
        "bracket_may_mean": "",
        "derivation": "reported",
        "value_raw": rows["amount"].astype(str) + " " + rows["unit_from"],
    })
    if long.duplicated(["food_id", "tagname"]).any():
        raise ValueError("A USDA food has two values for the same tagname")
    return long.reset_index(drop=True)
