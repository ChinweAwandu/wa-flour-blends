"""Match West African foods to their USDA counterparts, in a way that can be audited.

Why match at all: WAFCT 2019 has no amino acids except tryptophan. Protein quality
therefore needs amino acid data from USDA for the same food.

How: data/reference/match_rules.csv is a short hand-written list. Each rule says
"a WAFCT food in this group, whose scientific name and food name match these
patterns, corresponds to this exact USDA description, at this quality". Rules are
tried from top to bottom and the first one that fits is used. A food that fits
no rule is recorded as unmatched. Nothing is matched by fuzzy text similarity.

Match quality, adapted from the FAO/INFOODS Guidelines for Food Matching (v1.2, 2012):
    A     same species and same form (part of plant, refinement, raw or dried)
    B     same species, but the form, variety or processing differs or is not stated
    C     a different but related species used as a proxy; the note says how close
    none  no acceptable counterpart in Foundation Foods or SR Legacy

The scientific-name pattern must match from the first letter of the name
(re.match), so "Carica" finds Carica papaya but not Ficus carica.
"""
import re

import pandas as pd

from .config import SOURCE_FF, SOURCE_SR, SOURCE_WAFCT

# Cereals, starchy roots and tubers, legumes, fruits, nuts and seeds:
# the groups a flour or fruit-pulp ingredient can come from.
CANDIDATE_GROUPS = ["01", "02", "03", "05", "06"]
EXCLUDED_STATES = ["recipe_calculated", "cooked"]
RULE_SOURCES = {"sr_legacy": SOURCE_SR, "foundation": SOURCE_FF}
AMINO_ACIDS = ["TRP", "THR", "ILE", "LEU", "LYS", "MET", "CYS", "PHE", "TYR",
               "VAL", "ARG", "HIS", "ALA", "ASP", "GLU", "GLY", "PRO", "SER"]


def candidate_foods(foods):
    """WAFCT foods that could be a flour ingredient: plant groups, a named
    species (which drops breads, biscuits and breakfast cereals), not cooked."""
    keep = (
        (foods["source"] == SOURCE_WAFCT)
        & foods["group_code"].isin(CANDIDATE_GROUPS)
        & (foods["scientific_name"] != "")
        & ~foods["state"].isin(EXCLUDED_STATES)
    )
    return foods[keep].copy()


def resolve_rules(rules, usda_foods):
    """Attach the USDA food id to every rule, insisting on an exact, unique description."""
    rules = rules.copy()
    lookup = usda_foods.groupby(["source", "food_name"])["food_id"].apply(list).to_dict()
    ids, problems = [], []
    for rule in rules.itertuples():
        if rule.quality == "none":
            ids.append("")
            continue
        found = lookup.get((RULE_SOURCES[rule.usda_source], rule.usda_description), [])
        if len(found) != 1:
            problems.append(f"{rule.usda_description!r}: found {len(found)} times in {rule.usda_source}")
            ids.append("")
        else:
            ids.append(found[0])
    if problems:
        raise ValueError("Match rules that do not resolve:\n  " + "\n  ".join(problems))
    rules["usda_food_id"] = ids
    return rules


def apply_rules(candidates, rules):
    """One row per candidate food with the first rule that fits, or 'none'."""
    out = []
    for food in candidates.itertuples():
        chosen = None
        for rule in rules.itertuples():
            if rule.group and rule.group != food.group_code:
                continue
            if not re.match(rule.sci_pattern, food.scientific_name, re.IGNORECASE):
                continue
            if not re.search(rule.name_pattern, food.food_name, re.IGNORECASE):
                continue
            chosen = rule
            break
        matched = chosen is not None and chosen.quality != "none"
        out.append({
            "wafct_food_id": food.food_id,
            "wafct_food_name": food.food_name,
            "wafct_scientific_name": food.scientific_name,
            "wafct_state": food.state,
            "match_quality": chosen.quality if chosen is not None else "none",
            "usda_source": RULE_SOURCES[chosen.usda_source] if matched else "",
            "usda_food_id": chosen.usda_food_id if matched else "",
            "usda_food_name": chosen.usda_description if matched else "",
            "rule_number": chosen.Index + 1 if chosen is not None else 0,
            "note": chosen.note if chosen is not None
                    else "No counterpart found in USDA Foundation Foods or SR Legacy.",
        })
    return pd.DataFrame(out)


def add_audit_columns(matches, long, usda_foods):
    """Put the numbers an auditor needs next to each pair: water and protein on
    both sides and how many amino acids USDA reports. The INFOODS guideline says
    water must always be compared, and values adjusted if it differs by more than 10%."""
    def lookup(source_col, id_col, tag):
        values = long[long["tagname"] == tag].set_index(["source", "food_id"])["value"]
        keys = pd.MultiIndex.from_arrays([source_col, id_col])
        return values.reindex(keys).to_numpy()

    wafct_source = pd.Series(SOURCE_WAFCT, index=matches.index)
    out = matches.copy()
    sci = usda_foods.set_index(["source", "food_id"])["scientific_name"]
    out["usda_scientific_name"] = sci.reindex(
        pd.MultiIndex.from_frame(out[["usda_source", "usda_food_id"]])).fillna("").to_numpy()
    out["wafct_water_g"] = lookup(wafct_source, out["wafct_food_id"], "WATER")
    out["usda_water_g"] = lookup(out["usda_source"], out["usda_food_id"], "WATER")
    out["wafct_protein_g"] = lookup(wafct_source, out["wafct_food_id"], "PROTCNT")
    out["usda_protein_g"] = lookup(out["usda_source"], out["usda_food_id"], "PROTCNT")
    out["water_differs_over_10pct"] = (
        (out["usda_water_g"] - out["wafct_water_g"]).abs() / out["wafct_water_g"] > 0.10)
    # Protein per 100 g dry matter on each side, and their ratio. A ratio far from 1
    # means amino acids must be carried over per gram of protein, not per 100 g of food.
    wafct_dm = out["wafct_protein_g"] * 100 / (100 - out["wafct_water_g"])
    usda_dm = out["usda_protein_g"] * 100 / (100 - out["usda_water_g"])
    out["protein_dm_ratio_wafct_to_usda"] = (wafct_dm / usda_dm).round(2)
    amino = long[long["tagname"].isin(AMINO_ACIDS)].groupby(["source", "food_id"]).size()
    out["usda_amino_acids_reported"] = amino.reindex(
        pd.MultiIndex.from_frame(out[["usda_source", "usda_food_id"]])).fillna(0).astype(int).to_numpy()
    order = ["wafct_food_id", "wafct_food_name", "wafct_scientific_name", "wafct_state", "match_quality",
             "usda_source", "usda_food_id", "usda_food_name", "usda_scientific_name",
             "wafct_water_g", "usda_water_g", "water_differs_over_10pct",
             "wafct_protein_g", "usda_protein_g", "protein_dm_ratio_wafct_to_usda",
             "usda_amino_acids_reported", "rule_number", "note"]
    return out[order]
