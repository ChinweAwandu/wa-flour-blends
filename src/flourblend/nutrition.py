"""Stage 3: the nutrition science layer.

Run:  python -m flourblend.nutrition

Three questions the raw totals of Stage 2 cannot answer:
  1. How much of the iron and zinc can the body absorb?  -> phytate molar ratios
  2. How good is the protein, not just how much?          -> amino acid score
  3. How much nutrition per unit of energy?               -> nutrient density per 100 kcal

Every reference value used is in this file, next to its source. The decisions
document (docs/stage3_decisions.md) says how each source was checked.
"""
import numpy as np
import pandas as pd

from .config import PROCESSED, SOURCE_WAFCT

# ---------------------------------------------------------------- constants

# Molar masses, g/mol. Phytate is expressed as phytic acid (myo-inositol
# hexakisphosphate, C6H18O24P6): WAFCT's preferred method (AOAC 986.11) measures
# phytate phosphorus and assumes all of it is IP6 (WAFCT 2019 User Guide, section 5).
MOLAR_MASS = {"PHYTCPP": 660.04, "FE": 55.845, "ZN": 65.38, "VITC": 176.12}

# Phytate:iron molar ratio. Below 1, and preferably below 0.4, for meaningful iron
# absorption from cereal or legume foods without absorption enhancers
# (Hurrell & Egli 2010, Am J Clin Nutr 91:1461S; restated by Nielsen et al. 2013, Nutrients 5:3074).
PHYTATE_FE_LIMITS = (0.4, 1.0)

# Phytate:zinc molar ratio. Below 5 high, 5-15 moderate, above 15 low zinc availability,
# with about 50%, 30% and 15% absorption assumed
# (FAO/WHO 2004, Vitamin and mineral requirements in human nutrition, Tables 54 and 55).
PHYTATE_ZN_LIMITS = (5.0, 15.0)

# Ascorbic acid:iron molar ratio needed to raise iron absorption: 2:1 in meals with low
# to medium inhibitors, above 4:1 with high inhibitors (Teucher, Olivares & Cori 2004,
# Int J Vitam Nutr Res 74:403). The same paper: "AA is virtually destroyed during the
# baking process", so this ratio describes the raw ingredient, not the biscuit.
ASCORBIC_FE_LIMITS = (2.0, 4.0)

# Amino acid scoring patterns, mg per g protein (FAO 2013, Dietary protein quality
# evaluation in human nutrition, FAO Food and Nutrition Paper 92). Values checked against
# Gaudichon 2024 (Front Nutr 11:1437853, Table 1) and Millward 2012 (Br J Nutr 108:S31, Table 1).
SCORING_PATTERNS = {
    "child_6mo_3y": {"HIS": 20, "ILE": 32, "LEU": 66, "LYS": 57, "SAA": 27, "AAA": 52, "THR": 31, "TRP": 8.5, "VAL": 43},
    "older_child_adult": {"HIS": 16, "ILE": 30, "LEU": 61, "LYS": 48, "SAA": 23, "AAA": 41, "THR": 25, "TRP": 6.6, "VAL": 40},
}
PRIMARY_PATTERN = "older_child_adult"     # a biscuit is not a food for children under 3
ESSENTIAL = ["HIS", "ILE", "LEU", "LYS", "MET", "CYS", "PHE", "TYR", "THR", "TRP", "VAL"]
AA_NAME = {"HIS": "histidine", "ILE": "isoleucine", "LEU": "leucine", "LYS": "lysine",
           "SAA": "sulphur amino acids", "AAA": "aromatic amino acids", "THR": "threonine",
           "TRP": "tryptophan", "VAL": "valine"}

# Nutrient reference values for labelling, general population (Codex Guidelines on
# Nutrition Labelling CXG 2-1985, section 3.4.4.1), with a reference energy intake of
# 2000 kcal (same Guidelines, footnote to 3.4.4.2). Iron and zinc take the values for
# low-absorption diets, because flours like these make cereal- and legume-based diets:
#   iron 22 mg  (10% absorption: diets based on cereals, roots or tubers)
#   zinc 14 mg  (22% absorption: cereal-based diets, >50% energy from cereals or legumes)
# Codex gives no fibre value; 25 g is the WHO (2023) recommendation of at least 25 g
# naturally occurring dietary fibre per day for adults.
REFERENCE_INTAKE = {"PROTCNT": 50.0, "FIBTG": 25.0, "FE": 22.0, "ZN": 14.0}
REFERENCE_ENERGY_KCAL = 2000.0
DENSITY_CAP = 100.0      # % of reference per 100 kcal, cap per nutrient (as in the NRF index, Drewnowski 2009)


# ---------------------------------------------------------------- per-food indices

def molar_ratio(numerator_mg, denominator_mg, numerator, denominator):
    """Moles of one component per mole of the other. Works on numbers or arrays.
    The units cancel, so fresh weight, dry matter or a blend all give the same ratio."""
    return (numerator_mg / MOLAR_MASS[numerator]) / (denominator_mg / MOLAR_MASS[denominator])


def classify(ratio, limits, labels):
    """Put a ratio into one of three bands; NaN stays unclassified."""
    low, high = limits
    out = np.where(ratio < low, labels[0], np.where(ratio <= high, labels[1], labels[2]))
    return np.where(np.isnan(ratio), "no phytate value", out)


def amino_acid_profiles(long, matches):
    """Essential amino acids per gram of protein, carried over from the matched USDA food.

    Per gram of protein, not per 100 g of food: the WAFCT food and its USDA match often
    differ in protein (pearl millet flour holds 0.68 times the protein of USDA millet flour
    per 100 g dry matter), but the amino acid make-up of a species' protein varies much
    less than its protein content (FAO/INFOODS Guidelines for Food Matching 2012 ask for
    exactly this adjustment). Returns one row per WAFCT food with a complete profile.
    """
    usda = long[long["source"] != SOURCE_WAFCT]
    wide = usda.pivot_table(index=["source", "food_id"], columns="tagname", values="value")
    if not set(ESSENTIAL + ["PROTCNT"]) <= set(wide.columns):
        raise ValueError("USDA rows lack an essential amino acid column")
    per_g = wide[ESSENTIAL].div(wide["PROTCNT"], axis=0).dropna()       # mg amino acid per g protein
    m = matches[matches["usda_food_id"] != ""].copy()
    keys = pd.MultiIndex.from_frame(m[["usda_source", "usda_food_id"]])
    profile = per_g.reindex(keys)
    profile.index = m["wafct_food_id"]
    profile = profile.dropna()
    profile["SAA"] = profile["MET"] + profile["CYS"]
    profile["AAA"] = profile["PHE"] + profile["TYR"]
    meta = m.set_index("wafct_food_id")[["match_quality", "usda_food_id", "usda_food_name"]]
    return profile.join(meta)


def amino_acid_score(profile, pattern=PRIMARY_PATTERN):
    """Score = the lowest ratio of (mg amino acid per g protein) to the pattern.

    The amino acid with that lowest ratio is the limiting one. A score of 1 means the
    protein meets the pattern for every essential amino acid. This is the amino acid
    score only: no digestibility correction, because neither source reports digestibility.
    """
    ref = pd.Series(SCORING_PATTERNS[pattern])
    ratios = profile[ref.index].astype(float) / ref
    order = np.argsort(ratios.to_numpy(), axis=1)
    return pd.DataFrame({
        "score": ratios.min(axis=1),
        "limiting": ratios.columns[order[:, 0]],
        "second_limiting": ratios.columns[order[:, 1]],
        "second_ratio": np.sort(ratios.to_numpy(), axis=1)[:, 1],
    }, index=profile.index)


def nutrient_density(table):
    """% of the reference intake supplied per 100 kcal, for protein, fibre, iron, zinc.

    100 kcal is 5% of the 2000 kcal reference day, so a food at 5% for a nutrient
    supplies it in proportion to its energy. The score NDS4 is the mean of the four
    percentages, each capped at 100.
    """
    per_100_kcal = table[list(REFERENCE_INTAKE)].div(table["ENERC_KCAL"] / 100.0, axis=0)
    percent = per_100_kcal / pd.Series(REFERENCE_INTAKE) * 100.0
    out = percent.add_prefix("pct_ref_per_100kcal_")
    out["NDS4"] = percent.clip(upper=DENSITY_CAP).mean(axis=1)
    out["NDS4_relative_to_energy"] = out["NDS4"] / (100.0 * 100.0 / REFERENCE_ENERGY_KCAL)
    return out


def food_indices(long, foods, matches, food_ids):
    """All Stage 3 indices for the given WAFCT foods, one row per food."""
    rows = long[(long["source"] == SOURCE_WAFCT) & long["food_id"].isin(food_ids)]
    fresh = rows.pivot(index="food_id", columns="tagname", values="value")
    lowq = rows.pivot(index="food_id", columns="tagname", values="is_lower_quality")
    out = foods.set_index("food_id").loc[fresh.index, ["food_name", "scientific_name", "group_code"]].copy()

    out["phytate_fe_molar"] = molar_ratio(fresh["PHYTCPP"], fresh["FE"], "PHYTCPP", "FE")
    out["phytate_zn_molar"] = molar_ratio(fresh["PHYTCPP"], fresh["ZN"], "PHYTCPP", "ZN")
    out["ascorbic_fe_molar"] = molar_ratio(fresh["VITC"], fresh["FE"], "VITC", "FE")
    out["iron_band"] = classify(out["phytate_fe_molar"].to_numpy(dtype=float), PHYTATE_FE_LIMITS,
                                ["below 0.4 (favourable)", "0.4 to 1 (acceptable)", "above 1 (inhibitory)"])
    out["zinc_band"] = classify(out["phytate_zn_molar"].to_numpy(dtype=float), PHYTATE_ZN_LIMITS,
                                ["below 5 (high, ~50%)", "5 to 15 (moderate, ~30%)", "above 15 (low, ~15%)"])
    out["phytate_lower_quality"] = lowq.get("PHYTCPP").astype("boolean").fillna(False).astype(bool)
    out["fe_or_zn_lower_quality"] = (lowq.reindex(columns=["FE", "ZN"]).astype("boolean")
                                     .fillna(False).astype(bool).any(axis=1))

    profile = amino_acid_profiles(long, matches)
    for pattern in SCORING_PATTERNS:
        score = amino_acid_score(profile, pattern).reindex(out.index)
        out[f"aas_{pattern}"] = score["score"]
        out[f"limiting_{pattern}"] = score["limiting"]
    second = amino_acid_score(profile).reindex(out.index)
    out["second_limiting"] = second["second_limiting"]
    out["amino_acid_source"] = profile["usda_food_name"].reindex(out.index)
    out["amino_acid_match"] = matches.set_index("wafct_food_id")["match_quality"].reindex(out.index)
    # Cross-check: WAFCT reports its own tryptophan. Compare mg per g protein with USDA's.
    out["trp_per_g_protein_wafct"] = fresh["TRP"] / fresh["PROTCNT"]
    out["trp_per_g_protein_usda"] = profile["TRP"].reindex(out.index)

    out = out.join(nutrient_density(fresh))
    out["ENERC_KCAL"] = fresh["ENERC_KCAL"]
    return out.reset_index()


# ---------------------------------------------------------------- blends

def blend_inputs(long, matches, food_ids):
    """Per 100 g dry matter: the nutrients a blend needs, plus amino acids in mg.

    Blends are mixed on a dry-matter basis: a share of 0.2 means 20 g of the ingredient's
    dry matter in 100 g of the blend's dry matter. Flours sit at 5 to 12 g water, so for
    flours this is within a few percent of the share by weight as milled. For fresh
    ingredients (fruit pulp, tubers) it is the share after drying to a flour.
    """
    rows = long[(long["source"] == SOURCE_WAFCT) & long["food_id"].isin(food_ids)]
    dm = rows.pivot(index="food_id", columns="tagname", values="value_dm")
    keep = ["PROTCNT", "FIBTG", "FE", "ZN", "PHYTCPP", "VITC", "FAT", "ENERC_KCAL"]
    out = dm.reindex(columns=keep)
    profile = amino_acid_profiles(long, matches).reindex(out.index)
    for aa in SCORING_PATTERNS[PRIMARY_PATTERN]:
        out[aa] = profile[aa] * out["PROTCNT"]            # mg per 100 g dry matter
    return out


def blend(inputs, shares):
    """Composition of a blend. shares: dict food_id -> share (they must add up to 1).
    Every quantity per 100 g dry matter is a weighted sum; ratios and the amino acid
    score are computed after mixing, never averaged, because they are not linear."""
    weights = pd.Series(shares, dtype=float)
    if abs(weights.sum() - 1.0) > 1e-9:
        raise ValueError(f"Shares add up to {weights.sum()}, not 1")
    mixed = (inputs.loc[weights.index].mul(weights, axis=0)).sum(min_count=len(weights))
    out = mixed.to_dict()
    out["phytate_fe_molar"] = molar_ratio(mixed["PHYTCPP"], mixed["FE"], "PHYTCPP", "FE")
    out["phytate_zn_molar"] = molar_ratio(mixed["PHYTCPP"], mixed["ZN"], "PHYTCPP", "ZN")
    ref = pd.Series(SCORING_PATTERNS[PRIMARY_PATTERN])
    per_g = mixed[ref.index] / mixed["PROTCNT"]
    ratios = (per_g / ref).astype(float)
    if ratios.notna().all():
        ordered = ratios.sort_values()
        out["aas"], out["limiting"] = ordered.iloc[0], ordered.index[0]
        out["second_limiting"], out["second_ratio"] = ordered.index[1], ordered.iloc[1]
    else:
        out["aas"], out["limiting"] = np.nan, ""
        out["second_limiting"], out["second_ratio"] = "", np.nan
    return out


def blend_lines(inputs, bases, partners, shares):
    """Every base flour paired with every partner flour at each share of the partner."""
    rows = []
    for base in bases:
        for partner in partners:
            if partner == base:
                continue
            for share in shares:
                mix = {base: 1.0 - share, partner: share} if share > 0 else {base: 1.0}
                rows.append({"base": base, "partner": partner, "partner_share": share, **blend(inputs, mix)})
    return pd.DataFrame(rows)


def share_for_score(inputs, base, partner, target=1.0, pattern=PRIMARY_PATTERN):
    """Smallest share of `partner` that brings the blend's amino acid score to `target`.

    Solved exactly, not read off a grid. For amino acid j with pattern value r_j, the
    blend meets target t when
        (1 - s) * (a_j - t r_j P_a) + s * (b_j - t r_j P_b) >= 0
    where a_j, b_j are mg of j and P_a, P_b g protein per 100 g dry matter of base and
    partner. Multiplying out the ratio turns it into a straight line in s, which is also
    how Stage 4 will write the score as a linear constraint. Returns NaN if no share
    up to 1 reaches the target.
    """
    ref = pd.Series(SCORING_PATTERNS[pattern])
    A = inputs.loc[base, ref.index] - target * ref * inputs.loc[base, "PROTCNT"]
    B = inputs.loc[partner, ref.index] - target * ref * inputs.loc[partner, "PROTCNT"]
    if A.isna().any() or B.isna().any():
        return np.nan
    needed = 0.0
    for j in ref.index:
        if A[j] >= 0:
            continue
        if B[j] <= 0:
            return np.nan                      # the partner is short of j too: no share helps
        needed = max(needed, -A[j] / (B[j] - A[j]))
    return needed if needed <= 1 else np.nan


def pair_summary(lines, inputs, at_share=0.40):
    """One row per base and partner: the base alone, the blend at `at_share` (the most
    a partner can take when wheat must stay at 60% or more), and the exact share at
    which the amino acid score reaches 1."""
    rows = []
    for (base, partner), g in lines.groupby(["base", "partner"]):
        alone = g[g["partner_share"] == 0].iloc[0]
        at = g[np.isclose(g["partner_share"], at_share)].iloc[0]
        rows.append({
            "base": base, "partner": partner,
            "aas_base_alone": alone["aas"], "limiting_base_alone": alone["limiting"],
            f"aas_at_{int(at_share * 100)}pct": at["aas"], f"limiting_at_{int(at_share * 100)}pct": at["limiting"],
            "share_for_aas_1": share_for_score(inputs, base, partner, 1.0),
            "protein_base_alone": alone["PROTCNT"], f"protein_at_{int(at_share * 100)}pct": at["PROTCNT"],
            "phytate_fe_base_alone": alone["phytate_fe_molar"], f"phytate_fe_at_{int(at_share * 100)}pct": at["phytate_fe_molar"],
            "phytate_zn_base_alone": alone["phytate_zn_molar"], f"phytate_zn_at_{int(at_share * 100)}pct": at["phytate_zn_molar"],
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- run everything

BASES = ["01_043", "01_017", "01_039", "01_184"]           # wheat flour, pearl millet, sorghum, teff
PARTNERS = ["03_008", "03_005", "06_035", "06_013", "06_015", "03_042"]   # soya, cowpea, two melon seeds, sesame, locust bean
SHARES = [round(x, 2) for x in np.arange(0.0, 0.501, 0.05)]


def analyse():
    from .explore import analysis_foods, load_stage1

    foods, long, matches = load_stage1()
    used, _ = analysis_foods(foods, matches)
    indices = food_indices(long, foods, matches, used["food_id"])
    shortlist = pd.read_csv(PROCESSED / "stage2_species_shortlist.csv", dtype={"food_id": str})
    short_ids = shortlist.loc[shortlist["shortlisted"], "food_id"].tolist()
    inputs = blend_inputs(long, matches, sorted(set(BASES + PARTNERS + short_ids + ["01_043"])))
    lines = blend_lines(inputs, BASES, PARTNERS, SHARES)
    return {"indices": indices, "short_ids": short_ids, "inputs": inputs, "lines": lines,
            "pairs": pair_summary(lines, inputs), "foods": foods, "long": long, "matches": matches}


def write_tables(result):
    out = {
        "stage3_food_indices.csv": result["indices"],
        "stage3_blend_lines.csv": result["lines"],
        "stage3_blend_pairs.csv": result["pairs"],
        "stage3_reference_values.csv": reference_table(),
    }
    for name, table in out.items():
        table.to_csv(PROCESSED / name, index=False)
    return list(out)


def reference_table():
    """Every reference value in one table, with its source, for the report."""
    rows = []
    for pattern, values in SCORING_PATTERNS.items():
        for aa, v in values.items():
            rows.append({"quantity": f"scoring pattern {pattern}: {AA_NAME[aa]}", "value": v,
                         "unit": "mg/g protein", "source": "FAO 2013, Food and Nutrition Paper 92"})
    rows += [
        {"quantity": "phytate:iron molar ratio, preferred upper limit", "value": PHYTATE_FE_LIMITS[0], "unit": "mol/mol", "source": "Hurrell & Egli 2010"},
        {"quantity": "phytate:iron molar ratio, upper limit", "value": PHYTATE_FE_LIMITS[1], "unit": "mol/mol", "source": "Hurrell & Egli 2010"},
        {"quantity": "phytate:zinc molar ratio, high/moderate boundary", "value": PHYTATE_ZN_LIMITS[0], "unit": "mol/mol", "source": "FAO/WHO 2004, Table 54"},
        {"quantity": "phytate:zinc molar ratio, moderate/low boundary", "value": PHYTATE_ZN_LIMITS[1], "unit": "mol/mol", "source": "FAO/WHO 2004, Table 54"},
        {"quantity": "ascorbic acid:iron molar ratio, low-inhibitor meals", "value": ASCORBIC_FE_LIMITS[0], "unit": "mol/mol", "source": "Teucher et al. 2004"},
        {"quantity": "ascorbic acid:iron molar ratio, high-inhibitor meals", "value": ASCORBIC_FE_LIMITS[1], "unit": "mol/mol", "source": "Teucher et al. 2004"},
    ]
    for tag, v in REFERENCE_INTAKE.items():
        src = "WHO 2023 carbohydrate guideline" if tag == "FIBTG" else "Codex CXG 2-1985, 3.4.4.1"
        rows.append({"quantity": f"reference intake {tag}", "value": v, "unit": "g/day" if tag in ("PROTCNT", "FIBTG") else "mg/day", "source": src})
    rows.append({"quantity": "reference energy intake", "value": REFERENCE_ENERGY_KCAL, "unit": "kcal/day", "source": "Codex CXG 2-1985, footnote to 3.4.4.2"})
    for k, v in MOLAR_MASS.items():
        rows.append({"quantity": f"molar mass {k}", "value": v, "unit": "g/mol", "source": "standard atomic weights; phytic acid C6H18O24P6"})
    return pd.DataFrame(rows)



# ---------------------------------------------------------------- figures

SHORT_NAMES = {
    "01_043": "White wheat flour", "01_017": "Pearl millet", "01_184": "Teff", "01_039": "Sorghum",
    "03_042": "Locust bean, fermented", "03_008": "Soya bean", "03_005": "Cowpea, black",
    "06_035": "Melon seed (Citrullus)", "06_015": "Sesame", "06_013": "Melon seed (egusi)",
    "02_019": "Yam", "02_015": "Taro", "02_001": "Cassava",
    "05_053": "African star apple", "05_044": "Shea fruit", "05_045": "Sweet apple",
}


def make_figures(result):
    from . import figures
    from .explore import GROUP_LABEL

    ix = result["indices"].set_index("food_id")
    ids = ["01_043"] + [i for g in ("01", "03", "06", "02", "05") for i in result["short_ids"] if i.startswith(g)]
    table = pd.DataFrame({
        "category": ix.loc[ids, "group_code"].map(GROUP_LABEL),
        "aas": ix.loc[ids, f"aas_{PRIMARY_PATTERN}"],
        "limiting": ix.loc[ids, f"limiting_{PRIMARY_PATTERN}"].map(
            {"LYS": "Lys", "LEU": "Leu", "SAA": "SAA", "VAL": "Val", "TRP": "Trp", "THR": "Thr"}),
        "phytate_fe": ix.loc[ids, "phytate_fe_molar"],
        "phytate_zn": ix.loc[ids, "phytate_zn_molar"],
        "phytate_bracketed": ix.loc[ids, "phytate_lower_quality"],
        "nds_rel": ix.loc[ids, "NDS4_relative_to_energy"],
    })
    table.index = [SHORT_NAMES[i] for i in ids]
    partners = [p for p in PARTNERS if p != "03_042"]          # no amino acid data for locust bean
    style = {"03_008": ("#0072B2", "o"), "03_005": ("#56B4E9", "^"), "06_035": ("#D55E00", "s"),
             "06_013": ("#E69F00", "D"), "06_015": ("#7F4A1F", "v")}
    return {
        "stage3_food_profiles": figures.food_profile(table),
        "stage3_blend_amino_acid_score": figures.blend_curves(result["lines"], BASES, partners,
                                                              SHORT_NAMES, style),
    }


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    from . import figures
    from .config import ROOT

    result = analyse()
    write_tables(result)
    figures.style()
    figure_dir = ROOT / "reports" / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)
    for name, fig in make_figures(result).items():
        fig.savefig(figure_dir / f"{name}.png")
    print(result["pairs"].to_string(index=False))
