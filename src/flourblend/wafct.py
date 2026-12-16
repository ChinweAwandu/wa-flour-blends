"""Read the FAO/INFOODS West African Food Composition Table 2019 into tidy form.

The sheet "05 NV_sum_57 (per 100g EP)" is laid out as:
    row 0   English column headers, unit in brackets at the end, e.g. "Iron\n(mg)"
    row 1   French column headers
    row 2   INFOODS tagnames (WATER, PROTCNT, FE ...)
    row 3+  either a food-group heading (only the first column filled)
            or one food per row
All values are per 100 g edible portion on a fresh-weight basis (User Guide, section 5).
"""
import re

import pandas as pd

from .config import SOURCE_WAFCT, WAFCT_COMPONENT_SHEET, WAFCT_SHEET
from .values import parse_cell

# Columns that describe the food or a calculation factor rather than a nutrient amount.
FOOD_LEVEL_TAGS = {"EDIBLE1", "EDIBLE2", "SOP", "XFA", "XN"}

_UNIT = re.compile(r"\(([^()]+)\)\s*$")
_COOKED = re.compile(
    r"\b(boiled|cooked|fried|roasted|grilled|steamed|baked|stewed|toasted|smoked|blanched|popped|canned)\b",
    re.IGNORECASE,
)


def _read_sheet(path, sheet):
    # keep_default_na=False matters: the INFOODS tagname for sodium is "NA",
    # which pandas would otherwise read as a missing value.
    return pd.read_excel(path, sheet_name=sheet, header=None, dtype=object, keep_default_na=False)


def _blank(value):
    return value is None or (isinstance(value, float) and pd.isna(value)) or str(value).strip() == ""


def classify_state(name):
    """Coarse processing state from the food name. A heuristic, kept visible in foods.csv."""
    if "*" in name:
        return "recipe_calculated"   # WAFCT marks values calculated by recipe with an asterisk
    if _COOKED.search(name):
        return "cooked"
    lowered = name.lower()
    if "ferment" in lowered:
        return "fermented"
    if re.search(r"\b(flour|meal|grit|powder)\b", lowered):
        return "flour_or_meal"
    if re.search(r"\b(dried|dry)\b", lowered):
        return "dried"
    if re.search(r"\braw\b", lowered):
        return "raw"
    return "other"


def read_components(path):
    """Component dictionary from sheet 02: tagname, description, unit and the
    alternative tagname that a bracketed value may stand for (e.g. FIBTG -> FIBC)."""
    sheet = _read_sheet(path, WAFCT_COMPONENT_SHEET)
    rows = []
    for _, row in sheet.iloc[2:].iterrows():       # rows 0-1 are the English/French headers
        tag_text = str(row[2]).strip()
        if _blank(row[2]):
            continue
        parts = [p.strip(" []") for p in tag_text.split(" or ")]
        if parts[0] == "ENERC":                    # listed twice, once per unit
            parts[0] = "ENERC_KJ" if str(row[3]).strip() == "kJ" else "ENERC_KCAL"
        rows.append({
            "tagname": parts[0],
            "bracket_may_mean": "|".join(parts[1:]),
            "description": str(row[0]).strip(),
            "unit": str(row[3]).strip(),
            "method_or_definition": "" if _blank(row[8]) else str(row[8]).strip(),
        })
    return pd.DataFrame(rows)


def read_wafct(path):
    """Return (foods, long, parse_audit).

    foods        one row per food with its descriptors
    long         one row per food x component that has a value (blanks are not rows)
    parse_audit  how many cells of each kind every column held, for checking the rule
    """
    sheet = _read_sheet(path, WAFCT_SHEET)
    header, tags = sheet.iloc[0], sheet.iloc[2]
    if str(header[0]).strip() != "Code" or not str(header[3]).startswith("Scientific name"):
        raise ValueError("WAFCT sheet layout is not the one this reader was written for")

    # Work out tagname and unit for every value column (from column 5 onwards).
    columns = {}
    for j in range(5, sheet.shape[1]):
        tag = str(tags[j]).strip()
        unit_match = _UNIT.search(str(header[j]).strip())
        unit = unit_match.group(1) if unit_match else ""
        if tag == "ENERC":                       # energy appears twice, in kJ and in kcal
            tag = "ENERC_KJ" if unit == "kJ" else "ENERC_KCAL"
        if tag in {t for t, _ in columns.values()}:
            raise ValueError(f"Duplicate tagname {tag}")
        columns[j] = (tag, unit)
    missing_unit = [t for t, u in columns.values() if t not in FOOD_LEVEL_TAGS and u == ""]
    if missing_unit:
        raise ValueError(f"No unit found for {missing_unit}")

    bracket_meaning = read_components(path).set_index("tagname")["bracket_may_mean"].to_dict()

    foods, values, audit = [], [], {}
    group = None
    for _, row in sheet.iloc[3:].iterrows():
        if _blank(row[0]):
            continue
        if _blank(row[1]):                       # group heading, "English/French"
            group = str(row[0]).split("/")[0].strip()
            continue
        code, name = str(row[0]).strip(), str(row[1]).strip()
        food = {
            "source": SOURCE_WAFCT,
            "food_id": code,
            "food_name": name,
            "scientific_name": "" if _blank(row[3]) else " ".join(str(row[3]).split()),
            "food_group": group,
            "group_code": code[:2],
            "state": classify_state(name),
            "single_variety_record": "n=1" in name,
            "data_source_note": "" if _blank(row[4]) else str(row[4]).strip(),
        }
        for j, (tag, unit) in columns.items():
            value, is_trace, is_lower = parse_cell(row[j])
            kind = "blank" if pd.isna(value) else "trace" if is_trace else "bracket" if is_lower else "number"
            counts = audit.setdefault(tag, {"number": 0, "bracket": 0, "trace": 0, "blank": 0})
            counts[kind] += 1
            if tag in FOOD_LEVEL_TAGS:
                food[tag.lower()] = value
                continue
            if pd.isna(value):
                continue
            values.append({
                "source": SOURCE_WAFCT,
                "food_id": code,
                "tagname": tag,
                "value": value,
                "unit": unit,
                "is_trace": is_trace,
                "is_lower_quality": is_lower,
                "bracket_may_mean": bracket_meaning.get(tag, "") if is_lower else "",
                "derivation": "reported",
                "value_raw": str(row[j]).strip(),
            })
        foods.append(food)

    parse_audit = pd.DataFrame(audit).T.rename_axis("tagname").reset_index()
    return pd.DataFrame(foods), pd.DataFrame(values), parse_audit
