# wa-flour-blends

Which indigenous West African flours can partly replace wheat to improve protein
quality, fibre and bioavailable iron and zinc, while the blend can still be baked?

This repository answers that from public food composition data. It is being built
in stages. **Stage 1 (data pipeline) is done. Stages 2 to 8 are not started.**

## Run Stage 1

```bash
pip install -e ".[dev]"
python -m flourblend.download    # fetches the sources, writes data/raw/SOURCES.json
python -m flourblend.pipeline    # writes data/processed/
pytest
```

## Data sources

| Source | Version | Used for |
| --- | --- | --- |
| FAO/INFOODS Food Composition Table for Western Africa | WAFCT 2019, Excel datasheets | Everything it reports: proximates, minerals, vitamins, phytate |
| USDA FoodData Central, SR Legacy | April 2018 (final release) | Amino acids, and a wheat flour cross-check |
| USDA FoodData Central, Foundation Foods | October 2026 | Fonio only (no amino acids reported) |
| USDA SR Legacy ASCII files | 2018 | USDA's own INFOODS tagnames and scientific names |

URLs, download date and checksums are in `data/raw/SOURCES.json`.
The raw files and the processed tables are not committed (see `.gitignore`);
both are rebuilt by the two commands above.

## Layout

```
src/flourblend/      the package
  config.py          paths and source URLs
  download.py        fetch and fingerprint the raw files
  values.py          the rule for "tr", [brackets] and blanks
  wafct.py           read the West African table
  usda.py            read FoodData Central
  harmonise.py       same carbohydrate and energy definitions, dry-matter basis
  match.py           WAFCT food -> USDA food, by written rules
  validate.py        range, sum-of-proximates and consistency checks
  pipeline.py        runs all of the above
data/reference/      hand-written tables: match rules, tagname crosswalk
data/raw/            downloads (not committed)
data/processed/      outputs (not committed)
tests/               pytest
docs/                one decisions file per stage
```

## What Stage 1 produces

`data/processed/composition_long.csv` is the main table: one row per food and
component, per 100 g edible portion, with INFOODS tagnames, a dry-matter column
and flags for trace and lower-quality values. `food_match_table.csv` is the audit
table for the WAFCT to USDA matches. `docs/stage1_decisions.md` explains every choice.

## Citation of the data

Vincent, A. et al. 2020. *FAO/INFOODS Food Composition Table for Western Africa
(2019) User Guide & Condensed Food Composition Table.* Rome, FAO.

U.S. Department of Agriculture, Agricultural Research Service. *FoodData Central.*
fdc.nal.usda.gov. SR Legacy (2018) and Foundation Foods (October 2026).
