"""Stage 5: validation against the B.Sc. dissertation (Awandu 2026, Bowen University).

Run:  python -m flourblend.dissertation

The dissertation made five biscuits, A to E, replacing 0 to 40% of wheat flour
with malted pearl millet flour and African star apple pulp flour in a fixed
4:1 ratio, and measured them. This module "bakes" the same recipe on paper
from the food composition tables and compares the prediction with each
measured value that has a counterpart in the tables.

How a biscuit is predicted, per batch of the dissertation's Table 3.2:
  1. each ingredient's nutrients = grams used x table value per 100 g
  2. vitamins are multiplied by the West African table's retention factors for
     baking (sheet "08 Retention factors", row "Stem, flower, fruit, corn,
     seed / Baked or roasted"); minerals, protein, fat, fibre and phytate are
     kept (factor 1 in that row, or conserved by definition)
  3. biscuit mass = the batch's dry matter / (1 - the moisture the dissertation
     measured for that biscuit); the added water and the flours' own water
     leave in the oven, so the measured moisture fixes how much is left
  4. per 100 g biscuit = nutrient / biscuit mass x 100

Nothing is fitted to the measurements. The only measured value used as an
input is each biscuit's moisture, which sets the basis (per 100 g as eaten).
"""
import re
import zipfile
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd

from .config import PROCESSED, RAW, REFERENCE, SOURCE_WAFCT, SOURCES, WAFCT_SHEET

SAMPLES = ["A", "B", "C", "D", "E"]
SUBSTITUTION = {"A": 0, "B": 10, "C": 20, "D": 30, "E": 40}     # % of wheat flour replaced

# The dissertation's own yield, section 3.2.2: 1.25 kg of pulp gave 400 g of flour.
STAR_APPLE_PULP_G, STAR_APPLE_FLOUR_G = 1250.0, 400.0
STAR_APPLE_FRUIT = "05_053"

# Which table record stands for each ingredient. The dissertation names the
# brands (section 3.1.1): Diamond wheat flour, Dangote sugar, Mr. Chef salt,
# DE RICH baking powder, all bought in Ibadan, so the Nigerian fortified records
# are the primary match. Alternatives are run as variants.
PRIMARY = {
    "wheat_flour": "01_089",        # Wheat flour, white, fortified with iron and vitamins A, B1, B2, B3 (Nigeria)
    "millet_flour": "01_017",       # Pearl millet, whole grains (with bran), raw: the grain that was malted
    "star_apple_flour": STAR_APPLE_FRUIT,   # fresh pulp, converted to the flour's dry matter
    "margarine": "11_029",          # Margarine, fortified with vitamin A and D (Nigeria)
    "sugar": "13_027",              # Sugar, white, fortified with vitamin A (Nigeria)
    "salt": "13_015",               # Salt
    "baking_powder": "13_019",      # Baking soda: the table has no baking powder; a proxy for its sodium and ash
}
VARIANTS = {
    "millet flour with bran removed (the flour was sieved)": {"millet_flour": "01_063"},
    "unfortified wheat flour": {"wheat_flour": "01_043"},
    "no vitamin loss in baking": {"retention": "none"},
    "malting removes all millet phytate": {"scale": {"millet_flour": {"PHYTCPP": 0.0}}},
}

# Measured analyte -> table tagname. Anything not listed has no table counterpart.
ANALYTE_TAG = {
    "Ash content (%)": "ASH", "Crude fibre (%)": "FIBTG", "Fat content (%)": "FAT",
    "Crude protein (%)": "PROTCNT", "Vitamin A (µg/100g)": "VITA_RAE", "Vitamin B1 (mg/100g)": "THIA",
    "Vitamin B2 (mg/100g)": "RIBF", "Vitamin B3 (mg/100g)": "NIA", "Vitamin C (mg/100g)": "VITC",
    "Calcium": "CA", "Iron": "FE", "Magnesium": "MG", "Phosphorous": "P", "Potassium": "K",
    "Sodium": "NA", "Zinc": "ZN", "Phytic acid (mg/100g)": "PHYTCPP",
}
NOT_IN_TABLES = ["Carbohydrate (%)", "Manganese", "Oxalate (mg/100g)", "Saponin (mg/100g)",
                 "Total Phenolic Content (mg GAE/100g)", "DPPH Radical Scavenging Activity (%)"]

RETENTION_ROW = ("Stem, flower, fruit, corn, seed", "Baked or roasted")
RETENTION_TAGS = ["CA", "FE", "MG", "P", "K", "NA", "ZN", "CU", "VITA_RAE", "VITD", "VITE", "THIA", "RIBF",
                  "NIA", "VITB6C", "FOL", "VITB12", "VITC", "PHYTCPP", "IP6"]


# ---------------------------------------------------------------- reading the dissertation

_W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
_CELL = re.compile(r"^\s*(-?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)\s*([a-e]*)\s*$")
RESULT_TABLES = {"Table 4.4": "Moisture content (%)", "Table 4.5": "Vitamin A (µg/100g)",
                 "Table 4.6": "Calcium", "Table 4.7": "Total Phenolic Content (mg GAE/100g)",
                 "Table 4.8": "Phytic acid (mg/100g)"}


def _tables(docx_path):
    """Every table in the document, as a list of rows of cell text."""
    with zipfile.ZipFile(docx_path) as archive:
        body = ET.fromstring(archive.read("word/document.xml")).find(_W + "body")
    out = []
    for table in body.iter(_W + "tbl"):
        out.append([[" ".join("".join(t.text or "" for t in cell.iter(_W + "t")).split())
                     for cell in row.iter(_W + "tc")] for row in table.iter(_W + "tr")])
    return out


def extract_measured(docx_path):
    """The measured means and standard deviations of Tables 4.4 to 4.8, read from the
    document itself so nothing is retyped. Each table is found by its column header."""
    rows = []
    tables = _tables(docx_path)
    for label, first_column in RESULT_TABLES.items():
        found = [t for t in tables if len(t) == 6 and t[0][0] == "SAMPLES" and first_column in t[0]]
        if len(found) != 1:
            raise ValueError(f"{label}: found {len(found)} tables with column {first_column!r}")
        header = found[0][0]
        for row in found[0][1:]:
            for column, cell in zip(header[1:], row[1:]):
                if not column:
                    continue
                m = _CELL.match(cell)
                if m is None:
                    raise ValueError(f"{label}, sample {row[0]}, {column}: cannot read {cell!r}")
                rows.append({"source_table": label, "sample": row[0], "analyte": column,
                             "mean": float(m.group(1)), "sd": float(m.group(2)), "duncan_group": m.group(3)})
    return pd.DataFrame(rows)


def extract_recipe(docx_path):
    """Grams of each ingredient per batch, Table 3.2."""
    found = [t for t in _tables(docx_path) if t and t[0][0] == "Ingredients"]
    if len(found) != 1:
        raise ValueError("Recipe table (Table 3.2) not found exactly once")
    table = found[0]
    samples = table[1][1:]
    rows = []
    for line in table[2:]:
        for sample, cell in zip(samples, line[1:]):
            rows.append({"ingredient": line[0], "sample": sample, "amount": 0.0 if cell in ("-", "") else float(cell)})
    return pd.DataFrame(rows)


INGREDIENT_KEY = {"Wheat flour (g)": "wheat_flour", "Malted pearl millet flour (g)": "millet_flour",
                  "African star apple flour (g)": "star_apple_flour", "Margarine (g)": "margarine",
                  "Granulated sugar (g)": "sugar", "Baking powder (g)": "baking_powder", "Salt (g)": "salt",
                  "Water (mL)": "water"}


def write_reference(docx_path):
    """Run once with the dissertation at hand; writes the two reference tables."""
    extract_measured(docx_path).to_csv(REFERENCE / "dissertation_measured.csv", index=False)
    recipe = extract_recipe(docx_path)
    recipe["key"] = recipe["ingredient"].map(INGREDIENT_KEY)
    recipe.to_csv(REFERENCE / "dissertation_recipe.csv", index=False)


# ---------------------------------------------------------------- the forward model

def retention_factors():
    """The West African table's retention factors for baked plant foods."""
    sheet = pd.read_excel(RAW / SOURCES["wafct_2019"]["file"], sheet_name="08 Retention factors",
                          header=None, dtype=object)
    row = sheet[(sheet[0].astype(str).str.strip() == RETENTION_ROW[0])
                & (sheet[1].astype(str).str.strip() == RETENTION_ROW[1])]
    if len(row) != 1:
        raise ValueError("Retention-factor row for baked plant foods not found exactly once")
    values = [float(str(v).rstrip("*#§ ")) for v in row.iloc[0, 4:4 + len(RETENTION_TAGS)]]
    return pd.Series(values, index=RETENTION_TAGS)


def star_apple_flour_moisture(long):
    """Moisture of the dissertation's star apple flour, from its own yield and the table's
    pulp dry matter: 1250 g pulp at the table's dry matter gave 400 g flour."""
    water = long[(long["source"] == SOURCE_WAFCT) & (long["food_id"] == STAR_APPLE_FRUIT)
                 & (long["tagname"] == "WATER")]["value"].iloc[0]
    dry = STAR_APPLE_PULP_G * (100 - water) / 100
    return 100 * (1 - dry / STAR_APPLE_FLOUR_G)


def ingredient_table(long, mapping, moisture_star_apple):
    """Per 100 g of each ingredient as used. Star apple flour is the fresh pulp's dry
    matter brought to the flour's moisture; everything else is the table as listed."""
    tags = sorted(set(ANALYTE_TAG.values()) | {"WATER"})
    wafct = long[long["source"] == SOURCE_WAFCT]
    rows = {}
    for key, food in mapping.items():
        rec = wafct[wafct["food_id"] == food].set_index("tagname")
        if key == "star_apple_flour":
            values = rec["value_dm"].reindex(tags) * (100 - moisture_star_apple) / 100
            values["WATER"] = moisture_star_apple
        else:
            values = rec["value"].reindex(tags)
        rows[key] = values
    table = pd.DataFrame(rows).T
    return table


def predict(long, recipe, measured, mapping=None, retention="table", scale=None):
    """Predicted composition of biscuits A to E, per 100 g biscuit as eaten.

    scale: {ingredient key: {tagname: factor}}, to ask "what if processing changed
    this ingredient's value" (e.g. malting removing millet phytate) without
    editing any table value.
    """
    mapping = {**PRIMARY, **(mapping or {})}
    ing = ingredient_table(long, mapping, star_apple_flour_moisture(long))
    for key, factors in (scale or {}).items():
        for tag, factor in factors.items():
            ing.loc[key, tag] = ing.loc[key, tag] * factor
    keep = retention_factors() if retention == "table" else pd.Series(1.0, index=RETENTION_TAGS)
    moisture = measured[measured["analyte"] == "Moisture content (%)"].set_index("sample")["mean"]
    out = []
    for sample in SAMPLES:
        grams = recipe[(recipe["sample"] == sample) & (recipe["key"] != "water")].set_index("key")["amount"]
        grams = grams.reindex(ing.index).fillna(0.0)
        dry_matter = float((grams * (100 - ing["WATER"].fillna(0)) / 100).sum())
        biscuit_g = dry_matter / (1 - moisture[sample] / 100)
        totals = (ing.drop(columns="WATER").mul(grams, axis=0) / 100).sum(min_count=1)
        totals = totals * keep.reindex(totals.index).fillna(1.0)
        row = (totals / biscuit_g * 100).to_dict()
        row.update({"sample": sample, "substitution_pct": SUBSTITUTION[sample], "biscuit_g_per_batch": biscuit_g,
                    "batch_dry_matter_g": dry_matter})
        out.append(row)
    return pd.DataFrame(out).set_index("sample")


# ---------------------------------------------------------------- comparison

def compare(predicted, measured, label):
    """For every analyte with a table counterpart: control A measured against predicted,
    and the change from A to E, measured against predicted."""
    rows = []
    for analyte, tag in ANALYTE_TAG.items():
        m = measured[measured["analyte"] == analyte].set_index("sample")
        mA, mE = m.loc["A", "mean"], m.loc["E", "mean"]
        pA, pE = predicted.loc["A", tag], predicted.loc["E", tag]
        rows.append({
            "scenario": label, "analyte": analyte, "tagname": tag, "source_table": m["source_table"].iloc[0],
            "measured_A": mA, "predicted_A": pA,
            "measured_over_predicted_A": mA / pA if pA > 0 else np.nan,
            "measured_change_A_to_E": mE - mA, "predicted_change_A_to_E": pE - pA,
            "measured_change_pct": 100 * (mE / mA - 1),
            "predicted_change_pct": 100 * (pE / pA - 1) if pA > 0 else np.nan,
            "same_direction": bool(np.sign(round(mE - mA, 9)) == np.sign(round(pE - pA, 9))),
            "measured_monotonic": bool(np.all(np.diff(m.loc[SAMPLES, "mean"].to_numpy()) > 0)
                                       or np.all(np.diff(m.loc[SAMPLES, "mean"].to_numpy()) < 0)),
        })
    return pd.DataFrame(rows)


def phytate_breakeven(long, recipe, measured, mapping=None):
    """Could malting explain the measured fall in phytic acid?

    Scale millet phytate by r (1 = table, 0 = all removed by malting) and star apple
    phytate by q, predict E/A, and find what the measured E/A ratio requires.
    """
    base = {**PRIMARY, **(mapping or {})}
    p = predict(long, recipe, measured, mapping)
    ing = ingredient_table(long, base, star_apple_flour_moisture(long))
    target = (measured[(measured["analyte"] == "Phytic acid (mg/100g)") & (measured["sample"] == "E")]["mean"].iloc[0]
              / measured[(measured["analyte"] == "Phytic acid (mg/100g)") & (measured["sample"] == "A")]["mean"].iloc[0])
    grams = recipe[recipe["sample"] == "E"].set_index("key")["amount"]
    gramsA = recipe[recipe["sample"] == "A"].set_index("key")["amount"]
    mass_E, mass_A = p.loc["E", "biscuit_g_per_batch"], p.loc["A", "biscuit_g_per_batch"]
    wheat_E = grams["wheat_flour"] * ing.loc["wheat_flour", "PHYTCPP"] / 100
    millet_E = grams["millet_flour"] * ing.loc["millet_flour", "PHYTCPP"] / 100
    star_E = grams["star_apple_flour"] * ing.loc["star_apple_flour", "PHYTCPP"] / 100
    per100_A = gramsA["wheat_flour"] * ing.loc["wheat_flour", "PHYTCPP"] / 100 / mass_A * 100
    ratio = lambda r, q: (wheat_E + r * millet_E + q * star_E) / mass_E * 100 / per100_A
    # largest star apple multiplier q that still allows the target with all millet phytate removed
    q_max = (target * per100_A * mass_E / 100 - wheat_E) / star_E
    return {
        "measured_E_over_A": target,
        "predicted_E_over_A_table": ratio(1, 1),
        "predicted_E_over_A_millet_phytate_removed": ratio(0, 1),
        "predicted_E_over_A_millet_and_star_apple_removed": ratio(0, 0),
        "star_apple_multiplier_needed_if_millet_removed": q_max,
        "star_apple_flour_phytate_table_mg_per_100g": ing.loc["star_apple_flour", "PHYTCPP"],
        "star_apple_flour_phytate_needed_mg_per_100g": q_max * ing.loc["star_apple_flour", "PHYTCPP"],
        "wheat_phytate_share_of_E_predicted": wheat_E / (wheat_E + millet_E + star_E),
    }


def sodium_from_recipe(recipe, measured, long):
    """Sodium the recipe must put in biscuit A, from salt alone and from all salted
    ingredients: a check on the units of Table 4.6 that needs no flour data."""
    wafct = long[(long["source"] == SOURCE_WAFCT) & (long["tagname"].isin(["NA", "WATER"]))]
    na = lambda food: wafct[(wafct["food_id"] == food) & (wafct["tagname"] == "NA")]["value"].iloc[0]
    p = predict(long, recipe, measured)
    mass = p.loc["A", "biscuit_g_per_batch"]
    g = recipe[recipe["sample"] == "A"].set_index("key")["amount"]
    from_salt = g["salt"] * na(PRIMARY["salt"]) / 100
    return {"sodium_from_salt_mg_per_100g": from_salt / mass * 100,
            "sodium_all_ingredients_mg_per_100g": p.loc["A", "NA"],
            "sodium_measured_mg_per_100g": measured[(measured["analyte"] == "Sodium") & (measured["sample"] == "A")]["mean"].iloc[0]}


def analyse():
    from .explore import load_stage1

    foods, long, matches = load_stage1()
    measured = pd.read_csv(REFERENCE / "dissertation_measured.csv", keep_default_na=False)
    recipe = pd.read_csv(REFERENCE / "dissertation_recipe.csv", keep_default_na=False)
    scenarios = {"primary": {}}
    scenarios.update(VARIANTS)
    predictions, comparisons = {}, []
    for label, change in scenarios.items():
        retention = change.get("retention", "table")
        mapping = {k: v for k, v in change.items() if k not in ("retention", "scale")}
        predictions[label] = predict(long, recipe, measured, mapping, retention, change.get("scale"))
        comparisons.append(compare(predictions[label], measured, label))
    comparison = pd.concat(comparisons, ignore_index=True)
    return {"long": long, "measured": measured, "recipe": recipe, "predictions": predictions,
            "comparison": comparison, "retention": retention_factors(),
            "star_apple_moisture": star_apple_flour_moisture(long),
            "breakeven": {label: phytate_breakeven(long, recipe, measured, m)
                          for label, m in (("whole-grain millet", {}), ("bran-removed millet", {"millet_flour": "01_063"}))},
            "sodium": sodium_from_recipe(recipe, measured, long)}


def write_tables(R):
    pred = pd.concat([p.assign(scenario=k) for k, p in R["predictions"].items()]).reset_index()
    pred.to_csv(PROCESSED / "stage5_predicted_biscuits.csv", index=False)
    R["comparison"].to_csv(PROCESSED / "stage5_comparison.csv", index=False)
    pd.DataFrame([{"case": k, **v} for k, v in R["breakeven"].items()]).to_csv(
        PROCESSED / "stage5_phytate_breakeven.csv", index=False)
    pd.DataFrame([R["sodium"]]).to_csv(PROCESSED / "stage5_sodium_check.csv", index=False)
    R["retention"].rename("retention_factor").rename_axis("tagname").reset_index().to_csv(
        PROCESSED / "stage5_retention_factors.csv", index=False)


def make_figures(R):
    from . import figures
    return {"stage5_validation": figures.validation_figure(R["predictions"], R["measured"], R["comparison"])}


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    from . import figures
    from .config import ROOT

    R = analyse()
    write_tables(R)
    figures.style()
    figure_dir = ROOT / "reports" / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)
    for name, fig in make_figures(R).items():
        fig.savefig(figure_dir / f"{name}.png")
    c = R["comparison"]
    print(c[c["scenario"] == "primary"][["analyte", "measured_change_pct", "predicted_change_pct", "same_direction"]].round(1).to_string(index=False))
