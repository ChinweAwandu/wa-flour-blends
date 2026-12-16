"""Stage 1: raw files -> one tidy table, a match table and validation reports.

Run:  python -m flourblend.pipeline
"""
import pandas as pd

from . import harmonise, match, usda, validate, wafct
from .config import PROCESSED, RAW, REFERENCE, SOURCE_FF, SOURCE_SR, SOURCE_WAFCT, SOURCES
from .download import verify_raw


def _reference(name):
    # keep_default_na=False: "NA" is the sodium tagname, and blank notes should stay blank text.
    return pd.read_csv(REFERENCE / name, dtype=str, keep_default_na=False)


def run():
    verify_raw()
    PROCESSED.mkdir(parents=True, exist_ok=True)
    path = {key: RAW / source["file"] for key, source in SOURCES.items()}

    # 1. West African table.
    wafct_foods, wafct_long, parse_audit = wafct.read_wafct(path["wafct_2019"])
    components = wafct.read_components(path["wafct_2019"])

    # 2. USDA: definitions, the list of all published foods, then the match rules.
    nutr_def, food_des = usda.read_sr_definitions(path["sr_legacy_ascii"])
    usda_foods = pd.concat([
        usda.read_fdc_foods(path["fdc_sr_legacy"], "sr_legacy_food", SOURCE_SR, food_des),
        usda.read_fdc_foods(path["fdc_foundation"], "foundation_food", SOURCE_FF),
    ], ignore_index=True)
    rules = match.resolve_rules(_reference("match_rules.csv"), usda_foods)
    matches = match.apply_rules(match.candidate_foods(wafct_foods), rules)

    # 3. Tidy only the USDA foods that the match table uses.
    harmonisation = _reference("tagname_harmonisation.csv")
    harmonisation["factor"] = harmonisation["factor"].astype(float)
    wanted = matches[matches["usda_food_id"] != ""]
    usda_long = pd.concat([
        usda.tidy_fdc(path["fdc_sr_legacy"], wanted.loc[wanted["usda_source"] == SOURCE_SR, "usda_food_id"],
                      SOURCE_SR, nutr_def, harmonisation),
        usda.tidy_fdc(path["fdc_foundation"], wanted.loc[wanted["usda_source"] == SOURCE_FF, "usda_food_id"],
                      SOURCE_FF, nutr_def, harmonisation),
    ], ignore_index=True)
    used = usda_foods.merge(wanted[["usda_source", "usda_food_id"]].drop_duplicates(),
                            left_on=["source", "food_id"], right_on=["usda_source", "usda_food_id"])
    used = used[["source", "food_id", "food_name", "scientific_name", "food_group"]]

    # 4. One table, same definitions, plus a dry-matter column.
    foods = pd.concat([wafct_foods, used], ignore_index=True)
    long = pd.concat([wafct_long, usda_long], ignore_index=True)
    long = harmonise.add_derived(long)
    long = harmonise.add_dry_matter(long)
    long = long.sort_values(["source", "food_id", "tagname"]).reset_index(drop=True)
    matches = match.add_audit_columns(matches, long, usda_foods)

    # 5. Checks.
    summary, issues = validate.run_checks(long, foods)
    failed = summary[(summary["level"] == "must_pass") & (summary["n_flagged"] > 0)]
    if len(failed):
        raise RuntimeError(f"Checks that must pass have flags:\n{failed.to_string(index=False)}")

    # 6. Write everything.
    descriptions = foods.set_index(["source", "food_id"])[["food_name", "scientific_name", "food_group"]]
    for column, filename in [("value", "composition_wide_fresh.csv"), ("value_dm", "composition_wide_dry_matter.csv")]:
        descriptions.join(harmonise.wide(long, column)).to_csv(PROCESSED / filename)
    foods.to_csv(PROCESSED / "foods.csv", index=False)
    long.to_csv(PROCESSED / "composition_long.csv", index=False)
    matches.to_csv(PROCESSED / "food_match_table.csv", index=False)
    parse_audit.to_csv(PROCESSED / "wafct_parse_audit.csv", index=False)
    summary.to_csv(PROCESSED / "validation_summary.csv", index=False)
    issues.to_csv(PROCESSED / "validation_issues.csv", index=False)
    dictionary = (long.groupby(["tagname", "unit"])
                  .agg(n_foods_wafct=("source", lambda s: int((s == SOURCE_WAFCT).sum())),
                       n_foods_usda=("source", lambda s: int((s != SOURCE_WAFCT).sum())))
                  .reset_index()
                  .merge(components[["tagname", "description", "bracket_may_mean"]], on="tagname", how="left"))
    # Components that only USDA has take their description from USDA's own definition file.
    usda_names = (harmonisation.merge(nutr_def, on="usda_tagname")[["tagname", "description"]]
                  .drop_duplicates("tagname").rename(columns={"description": "usda_description"}))
    dictionary = dictionary.merge(usda_names, on="tagname", how="left")
    dictionary["description"] = dictionary["description"].fillna(dictionary["usda_description"])
    dictionary = dictionary.drop(columns="usda_description")
    dictionary.to_csv(PROCESSED / "nutrient_dictionary.csv", index=False)

    return {"foods": foods, "long": long, "matches": matches, "parse_audit": parse_audit,
            "summary": summary, "issues": issues, "dictionary": dictionary}


if __name__ == "__main__":
    result = run()
    foods, long = result["foods"], result["long"]
    print(f"foods: {len(foods)}  ({(foods['source'] == SOURCE_WAFCT).sum()} WAFCT, "
          f"{(foods['source'] != SOURCE_WAFCT).sum()} USDA)")
    print(f"values: {len(long)}  components: {long['tagname'].nunique()}")
    print(result["matches"]["match_quality"].value_counts().to_string())
    print(result["summary"].to_string(index=False))
