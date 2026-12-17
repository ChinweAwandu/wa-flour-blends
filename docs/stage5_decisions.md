# Stage 5: validation against the dissertation

Run: `python -m flourblend.dissertation` (needs Stage 1's tables). Code: `src/flourblend/dissertation.py`.
Tests: `tests/test_dissertation.py`. Outputs: `data/processed/stage5_*.csv`, `reports/figures/stage5_validation.png`.

## The question

Stages 1 to 4 predict a blend's nutrients from food composition tables. Before trusting them, test the
same arithmetic on a case where the answer was measured: the five biscuits of Awandu (2026, B.Sc.
dissertation, Bowen University). If the tables cannot reproduce what a laboratory measured in real
biscuits, every number in Stage 4 has to be read as "composition of the flours", not "what you eat".

## What was taken from the dissertation, and how

- **Formulation and recipe** (Tables 3.1 and 3.2): 200 g flour per batch, wheat replaced 0, 10, 20, 30 and
  40% by malted pearl millet flour and African star apple pulp flour in a fixed 4:1 ratio; margarine 80 g,
  sugar 40 g, baking powder 2 g, salt 1 g, water 50 mL; baked at 180 °C for 15 to 20 min.
- **Measured values** (Tables 4.4 to 4.8): read straight from the Word file by
  `extract_measured()`, which finds each table by its column header and parses every "mean ± SD letter"
  cell. Nothing was retyped. The result, 24 analytes × 5 biscuits, is
  `data/reference/dissertation_measured.csv`; the recipe is `data/reference/dissertation_recipe.csv`.
- **Processing facts used**: the star apple yield (1.25 kg pulp gave 400 g flour, section 3.2.2) and the
  shops (Ibadan: Diamond wheat flour, Dangote sugar, Mr. Chef salt, DE RICH baking powder).

These two CSVs are Chinwe's own data. They are committed so the validation runs without the thesis file;
remove them before publishing if the thesis is under embargo.

## The forward model ("baking on paper")

For each biscuit A to E:

1. nutrient in the batch = Σ grams of ingredient × table value per 100 g;
2. vitamins × the West African table's own retention factors for baked plant foods (sheet
   "08 Retention factors", row "Stem, flower, fruit, corn, seed / Baked or roasted"; vitamin C 0.1,
   thiamin 0.9, riboflavin and niacin 0.95, vitamin A 0.2; minerals and phytate 1.0);
3. biscuit mass = the batch's dry matter ÷ (1 − the moisture the dissertation measured for that biscuit);
4. value per 100 g biscuit = nutrient ÷ biscuit mass × 100.

**Nothing is fitted to the measurements.** The only measured number used as an input is each biscuit's
moisture, which sets the "per 100 g as eaten" basis. Using it is fair: water leaves in the oven and the
table cannot know how much.

### Which table record stands for each ingredient

| Ingredient | Record | Why |
|---|---|---|
| Wheat flour | 01_089 white, fortified (Nigeria) | bought in Ibadan; variant: 01_043 unfortified |
| Malted pearl millet flour | 01_017 whole grain, raw | the grain that was malted; WAFCT has no malted millet. Variant: 01_063 flour, bran removed |
| Star apple pulp flour | 05_053 raw fruit, brought to the flour's dry matter | WAFCT has the raw fruit only, no flour |
| Margarine | 11_029 fortified (Nigeria) | |
| Sugar | 13_027 white, fortified (Nigeria) | |
| Salt | 13_015 | |
| Baking powder | 13_019 baking soda | WAFCT has no baking powder; it only adds sodium and ash here |

**Star apple flour moisture** is not reported. It follows from the yield and the table: 1250 g pulp at the
table's 70.7% water holds 366 g dry matter; 400 g flour therefore holds 8.44% water. The pulp's values are
converted to that dry matter, which assumes drying and blanching lost nothing. For vitamin C that is an
upper bound.

**Is the star apple in the table at all?** Yes, but only as the raw fruit (05_053, *Chrysophyllum
albidum*). Its fibre [3.1], phytate [275] and zinc [0.98] are bracketed, which WAFCT uses for values of lower
quality or of a neighbouring component: the fibre may be crude fibre, the phytate may be from a different
method (Stage 1 records this as `bracket_may_mean`). Its vitamin C (127 mg/100 g) is not bracketed.

## Results

Percentages are the change from biscuit A (0%) to biscuit E (40%).

| Analyte | Measured A → E | Predicted A → E (whole-grain millet) | Verdict |
|---|---|---|---|
| Crude fibre | 2.44 → 3.23 g/100 g, +32.4% | 1.83 → 3.44, +88.0%; bran-removed millet +38.3% | **agrees** in direction and rank order (Spearman 1.0); size matches if the millet flour was sieved |
| Vitamin C | 60.33 → 78.67 mg/100 g, +30.4%, not monotonic (D = A) | 0.00 → 2.04 with 10% kept in baking; 0.00 → 20.44 with none lost | **fails** at the control; the rise of 18.3 mg is about what star apple could add only if baking destroyed none |
| Phytic acid | 11.42 → 9.67 mg/100 g, −15.3%, not monotonic (lowest D) | 80.3 → 174.4, +117.3%; bran-removed +72.0%; all millet phytate removed +14.4% | **fails** in direction and by about 7-fold in level |

Across all 17 analytes with a table counterpart, the measured and predicted changes from A to E go the same
way for 9. For the control biscuit, measured ÷ predicted lies within 2-fold for 5 of the 16 analytes with
a non-zero prediction (ash, crude fibre, fat, protein, niacin) and outside it for the other 11
(`stage5_comparison.csv`, figure panel d).

### Why fibre agrees

Both millet (9.0 g/100 g whole grain) and star apple pulp flour bring more fibre than white wheat flour
(2.8), so any sensible model predicts a rise. The size fits the bran-removed millet record better than the
whole-grain one, which is what you would expect if the malted flour was sieved after milling. One oddity
remains: crude fibre (acid–alkali digestion) recovers only part of the total dietary fibre that the table
lists, so the measured control (2.44) would be expected to sit below the predicted 1.83, not above it.
Either the wheat flour had more fibre than the table record, or the defatting step left some residue.

### Why vitamin C fails

None of the control biscuit's ingredients has any vitamin C in the table (wheat flour, margarine, sugar,
salt: 0). The model therefore predicts 0 mg in biscuit A, and the table's retention factor (10% kept when
plant foods are baked) leaves star apple adding at most 2.0 mg in E. The dissertation measured 60.33 mg in
A. That cannot come from the ingredients. The most likely explanation is the method: 2,6-dichlorophenol-
indophenol titration also counts other reducing substances, and heated or caramelised foods contain such
"reductones" ([Mapson 1943](https://doi.org/10.1038/152013a0) (not read in full)). A baked biscuit with
40 g sugar is such a food. The rise from A to E (18.3 mg) could be real star apple ascorbate, but only if
baking destroyed almost none of it, which the retention factors do not support.

### Why phytic acid fails

The table says both substitutes carry more phytate than white wheat flour (per 100 g dry matter: millet
whole grain 443, bran-removed millet 248, star apple 939, wheat 140), so blending them in must raise
phytate, unless processing removed it. Malting does lower cereal phytate, so the test is how much it would
need to remove:

- with all millet phytate gone, the model still predicts a 14.4% **rise** from A to E;
- to reach the measured 15.3% fall, star apple flour would also need at most 397 mg phytate per 100 g,
  46% of the 859 mg that the table implies (`stage5_phytate_breakeven.csv`).

So malting alone cannot explain the measured fall; star apple processing (salt soak, steam blanching,
drying) would also have to remove more than half its phytate, or the bracketed table value is from a
method that reads higher. Separately, the measured levels (9.5 to 11.4 mg/100 g) are about 7 times below
what even the plain wheat control should contain (80 mg/100 g biscuit from 123 mg/100 g flour). The
dissertation's method section says results are on a dry-weight basis, while Table 4.8 says mg/100 g of
sample; neither basis closes a 7-fold gap.

### The mineral and B-vitamin tables cannot be per 100 g of biscuit

This needs no composition table at all. Biscuit A contains 1 g salt per batch; the table gives salt 38.8 g sodium per 100 g,
so the salt alone puts **126.6 mg sodium per 100 g biscuit** (plus margarine: 553.7 in total). Table 4.6
reports 2.85 mg/100 g. Phosphorus (0.16 vs 68.1 predicted), iron (0.23 vs 4.0; 1.32 even for unfortified
flour) and potassium are off by 17 to 425-fold (measured ÷ predicted 0.058 for iron, 0.053 for potassium, 0.002 for phosphorus). These look like concentrations in the ash digest
(for example mg/L) that were not scaled back to the sample mass. Thiamin (38.08 mg/100 g) and riboflavin
(23.64) are about 80 times above anything a cereal biscuit can contain and may be in µg rather than mg.
Because of this, the measured falls in iron and zinc at 30 to 40% substitution should not be interpreted
until the raw laboratory sheets are checked.

### Protein and fat

Measured protein (12.30%) is 1.8 times the prediction (6.89%). 200 g of flour at 10.4% protein cannot give
a 307 g biscuit 12% protein, so this one is also worth checking against the raw Kjeldahl sheet. Fat (15.14%
measured vs 22.16% predicted) is lower than the 80 g margarine implies, which would fit a margarine with
less than the table's 80% fat or incomplete Soxhlet extraction.

## What Stage 5 means for Stages 3 and 4

- The **direction** of fibre change is reproduced; the tables can rank flours for fibre.
- **Phytate** from the tables should be read as a raw-ingredient upper bound. Processing (malting,
  fermentation, soaking) is not in the model, and the validation shows it can change the sign of the
  effect. Stage 6 will vary phytate values to show how sensitive the Stage 4 picks are to this.
- **Vitamin C** cannot be used for the enhancer ratio in baked products; Stage 3 already treated it as
  destroyed in baking (Teucher et al. 2004), and Stage 5 supports that choice.
- The dissertation itself would gain from a re-check of the units of Tables 4.5 and 4.6 and the vitamin C
  method before any publication.

## Decisions made without asking (defaults)

1. Retention factors from WAFCT's own sheet, not from another table, so the source stays the same.
2. The Nigerian fortified records for wheat flour, margarine and sugar, because the shops were in Ibadan.
   The unfortified wheat variant changes none of the three brief analytes; among minerals it changes iron only.
3. Baking soda stands in for baking powder; it affects only sodium and ash.
4. Measured moisture used for the basis; nothing else measured enters the prediction.
