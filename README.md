# wa-flour-blends

[![DOI](https://zenodo.org/badge/github/1520002199.svg)](https://doi.org/10.5281/zenodo.25854041)

Which indigenous West African flours can partly replace wheat to improve protein
quality, fibre and bioavailable iron and zinc, while the blend can still be baked?

This repository answers that from public food composition data. It was built in
stages, each with a decisions file in `docs/`. **Stages 1 to 7 are done and
archived on Zenodo as version 1.0.0; the write-up (Stage 8) is next** and will be
released as version 1.1.0.

## Quick start

Python 3.13 (any 3.10 or later should work; the results were made with 3.13.18).

```bash
python -m venv .venv
# activate it: source .venv/bin/activate   (Windows: .venv\Scripts\activate)
pip install -r requirements-lock.txt     # the exact versions behind every result
pip install --no-deps -e .
python -m flourblend.reproduce           # downloads, checks, rebuilds every table and figure (about 25 min)
python -m pytest                         # 73 tests
streamlit run app/streamlit_app.py       # the blend explorer
```

`python -m flourblend.reproduce --quick` does the same with a 20-draw Monte
Carlo (a few minutes). Each stage can also be run on its own:

```bash
python -m flourblend.download      # fetches the sources, checks them against data/raw/SOURCES.json
python -m flourblend.pipeline      # Stage 1: writes data/processed/
python -m flourblend.explore       # Stage 2: PCA, clustering, shortlist
python -m flourblend.nutrition     # Stage 3: molar ratios, amino acid scores, nutrient density, blends
python -m flourblend.optimise      # Stage 4: linear programme, Pareto front, weight sweep
python -m flourblend.dissertation  # Stage 5: the dissertation's biscuits, predicted vs measured
python -m flourblend.uncertainty   # Stage 6: constraint sensitivity and Monte Carlo (about 20 min)
```

**Same bytes or a clear stop.** On a fresh clone the raw files are downloaded
and must match the SHA-256 checksums recorded in `data/raw/SOURCES.json`. If FAO
or USDA has replaced a file, the download stops and says so instead of silently
producing different numbers. `python -m flourblend.download --force` rebuilds on
the new file deliberately.

## The blend explorer

`app/streamlit_app.py` puts the Stage 4 model behind sliders: choose the flours,
the wheat floor, the share caps, the energy band, the phytate cap and how much
protein quality, fibre and low phytate matter to you. It traces the Pareto front
with the same code as the analysis and shows the best blend for your priorities
against 100% wheat flour. A second tab checks any blend you type in, for example
a formulation from the laboratory. With equal priorities and the full grid it
returns Stage 4's blend B, which the tests check.

## Continuous integration

`.github/workflows/ci.yml` runs on every push and pull request: it installs the
locked versions, downloads and checks the sources (cached between runs),
rebuilds everything with the quick Monte Carlo, runs the tests and keeps the
rebuilt figures as a downloadable artefact.

## Data sources

| Source | Version | Used for |
| --- | --- | --- |
| FAO/INFOODS Food Composition Table for Western Africa | WAFCT 2019, Excel datasheets | Everything it reports: proximates, minerals, vitamins, phytate |
| USDA FoodData Central, SR Legacy | April 2018 (final release) | Amino acids, and a wheat flour cross-check |
| USDA FoodData Central, Foundation Foods | October 2026 | Fonio only (no amino acids reported) |
| USDA SR Legacy ASCII files | 2018 | USDA's own INFOODS tagnames and scientific names |

URLs, download date and checksums are in `data/raw/SOURCES.json`.
The raw files and the processed tables are not committed (see `.gitignore` and
the licence note below); `python -m flourblend.reproduce` rebuilds both.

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
  pipeline.py        runs all of the above (Stage 1)
  explore.py         Stage 2: PCA, clustering with stability, shortlist
  nutrition.py       Stage 3: reference values, molar ratios, amino acid score, blends
  optimise.py        Stage 4: PuLP model, epsilon-constraint front, weight sweep
  dissertation.py    Stage 5: recipe-based prediction of the dissertation's biscuits
  uncertainty.py     Stage 6: constraint sensitivity, Monte Carlo on composition (HiGHS)
  figures.py         figures for Stages 2 to 6
  reproduce.py       one command for every stage (Stage 7)
app/                 Streamlit blend explorer
data/reference/      hand-written tables: match rules, tagname crosswalk;
                     the dissertation's recipe and measured values (read from the thesis file)
data/raw/            downloads (not committed)
data/processed/      outputs (not committed)
reports/figures/     figures written by the code
tests/               pytest
docs/                one decisions file per stage
.github/workflows/   continuous integration
CITATION.cff         how to cite this software (read by GitHub and Zenodo)
LICENSE              MIT for the code; the data keep their own terms
```

## What Stage 1 produces

`data/processed/composition_long.csv` is the main table: one row per food and
component, per 100 g edible portion, with INFOODS tagnames, a dry-matter column
and flags for trace and lower-quality values. `food_match_table.csv` is the audit
table for the WAFCT to USDA matches. `docs/stage1_decisions.md` explains every choice.

## What Stage 2 found

157 candidate foods on 18 nutrients, per 100 g dry matter. Two principal
components carry 55.6% of the variance: one runs from refined starchy foods to
protein- and mineral-dense seeds, the other from storage seeds to fresh fruit
and tuber tissue. Only a two-group split of the foods is stable under
resampling. Fifteen species are shortlisted, three per food category, by a
written rule. `docs/stage2_decisions.md` gives the rule and what it costs.

![Principal components of 157 candidate foods on 18 nutrients (dry matter).](reports/figures/stage2_pca.png)

*Principal components of 157 candidate foods on 18 nutrients (dry matter).*

![Clusters of the candidate foods and their stability under resampling.](reports/figures/stage2_clusters.png)

*Clusters of the candidate foods and their stability under resampling.*

## What Stage 3 found

Lysine limits every cereal, and the oilseeds are short of it too; only pulses
lift a cereal's amino acid score to 1 (soya bean at about 25%, cowpea at about 40%
of the blend). The flours that most improve phytate:zinc and phytate:iron (melon
seeds, fermented locust bean) add little to protein quality. That conflict is what
Stage 4 has to resolve. Every reference value and its source is in
`docs/stage3_decisions.md`.

![Shortlisted flours against wheat: amino acid score, phytate ratios and nutrient density.](reports/figures/stage3_food_profiles.png)

*Shortlisted flours against wheat: amino acid score, phytate ratios and nutrient density.*

![Amino acid score of wheat and three other cereals as each legume or oilseed flour is blended in.](reports/figures/stage3_blend_amino_acid_score.png)

*Amino acid score of wheat and three other cereals as each legume or oilseed flour is blended in.*

## What Stage 4 found

With wheat held at 60% or more, the optimiser always uses exactly 60%. The 255
Pareto-optimal blends are built mostly from soya bean, fermented locust bean,
black cowpea and egusi melon seed. A blend containing soya bean wins 93.9% of
weightings of the three objectives, and the most-supported single blend (60%
wheat, 25% soya, 11.7% cowpea, 3.3% locust bean) more than triples
quality-adjusted protein (+239.3%) and fibre (+268.2%) against 100% wheat.
Neither pearl millet nor African star apple is on the front.
`docs/stage4_decisions.md` has the model, the front and the caveats.

![The 255 Pareto-optimal blends: protein quality, fibre and phytate index.](reports/figures/stage4_pareto_front.png)

*The 255 Pareto-optimal blends: protein quality, fibre and phytate index.*

![Which blend wins for each weighting of the three objectives.](reports/figures/stage4_weight_map.png)

*Which blend wins for each weighting of the three objectives.*

## What Stage 5 found

The dissertation's five biscuits (0 to 40% of wheat replaced by malted pearl
millet and star apple flour, 4:1) were rebuilt from the table values and the
thesis recipe, with nothing fitted. Crude fibre agrees: both rise, in the same
order (measured +32.4%, predicted +38.3% for bran-removed millet, +88.0% for
whole grain). Phytic acid does not: measured −15.3%, predicted +117.3%, and
still +14.4% if malting removed every trace of millet phytate. Vitamin C cannot
be predicted: the control biscuit's ingredients contain none, yet 60.33 mg/100 g
was measured. A salt mass balance (126.6 mg sodium per 100 g from the salt
alone, 2.85 reported) shows the mineral table is not on a per-100 g biscuit
basis. `docs/stage5_decisions.md` gives the reasons and what to re-check.

![Validation: the dissertation's measured biscuits against the table-based prediction.](reports/figures/stage5_validation.png)

*Validation: the dissertation's measured biscuits against the table-based prediction.*

## What Stage 6 found

Changing one constraint at a time (24 settings) never moves wheat off its floor,
and soya is in the most-supported blend in all 24, cowpea in 22. Its gains over
wheat stay between +174.2% and +268.3% protein quality and +141.4% and +329.0%
fibre. Redrawing every composition value 500 times (cultivar spread) brings the
exact Stage 4 blend back in 57.0% of draws, but the blend held fixed improves
protein quality and fibre in every draw (median +211.0% and +266.1%). Because
it sits exactly on the "no worse than wheat" phytate rule, it keeps that rule in
only 53.6% of draws; blend B, with a margin, keeps it in 90.0%. African star
apple never enters the blend. `docs/stage6_decisions.md` has the method and
both spread scenarios.

![Blend A under 24 one-at-a-time changes of the constraints.](reports/figures/stage6_constraint_sensitivity.png)

*Blend A under 24 one-at-a-time changes of the constraints.*

![Monte Carlo on the composition values: 500 draws at each of two spreads.](reports/figures/stage6_monte_carlo.png)

*Monte Carlo on the composition values: 500 draws at each of two spreads.*

## Licence and data terms

The code and documentation are under the MIT licence (`LICENSE`). The data are
not: the FAO/INFOODS table may be reused for research and non-commercial purposes
with acknowledgement, and tables and figures derived from it carry that
condition; USDA FoodData Central is in the public domain. That is why the raw
files and processed tables are rebuilt by the code instead of being committed.
`data/reference/dissertation_*.csv` hold measured values from Awandu (2026); remove
them before publishing if the dissertation is under embargo.

## How to cite

Awandu, C. F. (2026). *flourblend: West African composite flours from public food
composition data* (Version 1.0.0) [Software]. Zenodo.
https://doi.org/10.5281/zenodo.25854042

To cite the project whatever the version, use the concept DOI
[10.5281/zenodo.25854041](https://doi.org/10.5281/zenodo.25854041), which always resolves
to the latest release. GitHub's "Cite this repository" button reads `CITATION.cff`.

## Citation of the data

Vincent, A. et al. 2020. *FAO/INFOODS Food Composition Table for Western Africa
(2019) User Guide & Condensed Food Composition Table.* Rome, FAO.

U.S. Department of Agriculture, Agricultural Research Service. *FoodData Central.*
fdc.nal.usda.gov. SR Legacy (2018) and Foundation Foods (October 2026).
