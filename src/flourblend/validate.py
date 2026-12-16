"""Checks on the tidy table.

Most checks follow the FAO/INFOODS Guidelines for Checking Food Composition Data
prior to the Publication of a User Table/Database (v1.0, 2012), section 3.2.
A check never changes a value. It reports, and a person decides.

Two levels:
    must_pass  about our own reading of the files. Any flag here stops the pipeline.
    review     about the foods themselves. Flags are listed for a person to read.
"""
import pandas as pd

from .config import SOURCE_WAFCT
from .harmonise import ENERGY_FACTORS, PROXIMATES, wide

# Sum of proximates: 97-103 g preferred, 95-105 g acceptable (INFOODS 2012, after
# Greenfield and Southgate 2003).
SOP_PREFERRED = (97.0, 103.0)
SOP_ACCEPTABLE = (95.0, 105.0)

# Largest amount that makes physical sense per 100 g, by unit.
UNIT_LIMIT = {"g": 100.0, "mg": 100_000.0, "mcg": 100_000_000.0, "kcal": 900.0, "kJ": 3700.0}

MINERALS_MG = ["CA", "FE", "MG", "P", "K", "NA", "ZN", "CU"]


def run_checks(long, foods):
    """Return (summary, issues). summary has one row per check, issues one row per failing food."""
    summary, issues = [], []
    table = wide(long)
    names = foods.set_index(["source", "food_id"])["food_name"]

    def record(check, level, tested, failing, detail_column=None, reference=""):
        summary.append({"check": check, "level": level, "n_tested": int(tested),
                        "n_flagged": int(len(failing)), "reference": reference})
        for key, row in failing.iterrows():
            issues.append({"check": check, "level": level, "source": key[0], "food_id": key[1],
                           "food_name": names.get(key, ""),
                           "detail": "" if detail_column is None else f"{detail_column}={row[detail_column]:.2f}"})

    # 1. Structure: one value per food and component, one unit per component.
    dup = long[long.duplicated(["source", "food_id", "tagname"], keep=False)]
    summary.append({"check": "one value per food and tagname", "level": "must_pass",
                    "n_tested": len(long), "n_flagged": len(dup), "reference": ""})
    units = long.groupby("tagname")["unit"].nunique()
    summary.append({"check": "one unit per tagname", "level": "must_pass",
                    "n_tested": len(units), "n_flagged": int((units > 1).sum()), "reference": ""})

    # 2. Ranges: nothing negative, nothing above what 100 g can hold.
    limit = long["unit"].map(UNIT_LIMIT)
    bad = long[(long["value"] < 0) | (long["value"] > limit)]
    summary.append({"check": "values within 0 and the physical maximum for the unit", "level": "must_pass",
                    "n_tested": len(long), "n_flagged": len(bad), "reference": ""})
    for row in bad.itertuples():
        issues.append({"check": "values within 0 and the physical maximum for the unit", "level": "must_pass",
                       "source": row.source, "food_id": row.food_id,
                       "food_name": names.get((row.source, row.food_id), ""),
                       "detail": f"{row.tagname}={row.value} {row.unit}"})

    # 3. Sum of proximates, recalculated from the parts. Alcohol counts as 0 when absent.
    parts = table.reindex(columns=PROXIMATES).copy()
    parts["ALC"] = parts["ALC"].fillna(0.0)
    complete = parts.dropna()
    sop = complete.sum(axis=1).rename("SOP").to_frame()
    outside_pref = sop[(sop["SOP"] < SOP_PREFERRED[0]) | (sop["SOP"] > SOP_PREFERRED[1])]
    outside_acc = sop[(sop["SOP"] < SOP_ACCEPTABLE[0]) | (sop["SOP"] > SOP_ACCEPTABLE[1])]
    ref = "INFOODS 2012 checking guidelines, 3.2"
    record("sum of proximates within 97 to 103 g (preferred)", "review", len(sop), outside_pref, "SOP", ref)
    record("sum of proximates within 95 to 105 g (acceptable)", "review", len(sop), outside_acc, "SOP", ref)
    summary.append({"check": "foods where the sum of proximates cannot be calculated (a part is blank)",
                    "level": "info", "n_tested": len(parts), "n_flagged": len(parts) - len(complete),
                    "reference": ""})

    # 4. WAFCT only: our recalculated sum must equal the sum printed in the table.
    #    This is a check on our reading of the file, not on the food.
    printed = foods[foods["source"] == SOURCE_WAFCT].set_index(["source", "food_id"])["sop"]
    both = sop.join(printed.rename("printed"), how="inner").dropna()
    both["difference"] = (both["SOP"] - both["printed"]).abs()
    # Tolerance from rounding alone: seven parts printed to 0.1 g can each be off by
    # 0.05 g (0.35 g in all). The printed sum has three significant figures, so it is
    # rounded to 0.1 g below 100 (0.05 g) and to a whole gram from 100 up (0.5 g).
    tolerance = both["printed"].apply(lambda printed: 0.85 if printed >= 100 else 0.40)
    record("recalculated sum of proximates equals the printed one (rounding tolerance)", "must_pass",
           len(both), both[both["difference"] > tolerance + 1e-9], "difference")

    # 5. Energy recalculated from the parts must equal the energy in the table
    #    (WAFCT printed value). Tolerance: 3 kcal or 2%, whichever is larger,
    #    because every part is rounded to one decimal before printing.
    kcal = sum(parts[tag] * ENERGY_FACTORS[tag][0] for tag in ENERGY_FACTORS)
    energy = pd.DataFrame({"recalculated": kcal, "printed": table.get("ENERC_KCAL")}).dropna()
    energy = energy[energy.index.get_level_values("source") == SOURCE_WAFCT]
    energy["difference"] = (energy["recalculated"] - energy["printed"]).abs()
    tolerance = (0.02 * energy["printed"]).clip(lower=3.0)
    record("recalculated energy equals printed energy (3 kcal or 2%)", "review",
           len(energy), energy[energy["difference"] > tolerance], "difference",
           "WAFCT 2019 User Guide, Table 5")

    # 6. Ash must be at least the sum of the minerals (mg converted to g).
    minerals = table.reindex(columns=MINERALS_MG).sum(axis=1, min_count=1) / 1000.0
    ash = pd.DataFrame({"ash": table.get("ASH"), "minerals_g": minerals}).dropna()
    ash["excess"] = ash["minerals_g"] - ash["ash"]
    record("ash is at least the sum of minerals", "review", len(ash), ash[ash["excess"] > 0.05], "excess", ref)

    # 7. Fatty acid classes cannot add up to more than total fat.
    fatty = table.reindex(columns=["FASAT", "FAMS", "FAPU"]).sum(axis=1, min_count=3)
    fat = pd.DataFrame({"fat": table.get("FAT"), "fatty_acids": fatty}).dropna()
    fat["excess"] = fat["fatty_acids"] - fat["fat"]
    record("saturated + mono + poly fatty acids do not exceed fat", "review",
           len(fat), fat[fat["excess"] > 0.1], "excess", ref)

    return pd.DataFrame(summary), pd.DataFrame(issues)
