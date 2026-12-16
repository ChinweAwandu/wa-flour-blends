# Stage 1: data pipeline. What was done and why

All numbers below were printed by the pipeline run of 2026-12-16
(Python 3.13.18, pandas 3.0.5, openpyxl 3.1.5).

## 1. Sources

| Key | File | Version | Downloaded (UTC) | SHA-256 (first 16) |
| --- | --- | --- | --- | --- |
| wafct_2019 | WAFCT_2019.xlsx | WAFCT 2019; file dated 2020-03-04 on the FAO server | 2026-12-16 | bca8e44f7a41fdd5 |
| wafct_2019_user_guide | WAFCT_2019_UserGuide.pdf | WAFCT 2019 | 2026-12-16 | 5e725200d4b92212 |
| fdc_foundation | FoodData_Central_foundation_food_csv_2026-10-29.zip | Foundation Foods, October 2026 | 2026-12-16 | c3158a5d1b758f56 |
| fdc_sr_legacy | FoodData_Central_sr_legacy_food_csv_2018-04.zip | SR Legacy, April 2018 | 2026-12-16 | b80817294b885053 |
| sr_legacy_ascii | SR-Leg_ASC.zip | SR Legacy ASCII, 2018 | 2026-12-16 | 79705f75a7306d09 |

Full URLs, byte counts and full checksums: `data/raw/SOURCES.json`.

**Why a checksum.** A URL can serve a different file tomorrow. The SHA-256 is a
fingerprint of the exact bytes. `pipeline.py` refuses to run if a raw file does
not match its recorded fingerprint, so a result can always be tied to one file.

**Why a fifth file.** FoodData Central identifies nutrients by number and does
not ship INFOODS tagnames. The older SR Legacy ASCII release does (`NUTR_DEF.txt`),
and it also carries scientific names (`FOOD_DES.txt`). Taking tagnames from USDA's
own file is safer than typing them from memory.

## 2. What is in the West African table

Sheet `05 NV_sum_57 (per 100g EP)`: 1,028 foods in 14 food groups. After
separating five food-level columns (EDIBLE1, EDIBLE2, SOP, XFA, XN) there are
53 nutrient columns, counting energy in kJ and in kcal separately. All values
are per 100 g edible portion, fresh weight (User Guide, section 5).

The reader classified all 59,624 value cells (1,028 x 58):

| Kind of cell | Count | Our rule |
| --- | --- | --- |
| number | 51,285 | kept |
| `[number]` | 2,025 | kept, flagged `is_lower_quality` |
| `tr` or `[tr]` | 342 (4 bracketed) | 0.0, flagged `is_trace` |
| blank | 5,972 | missing, never 0 |

No cell fell outside these four kinds. If one ever does, the reader stops with
an error instead of guessing.

### The three rules, with their source

**Trace -> 0, flagged.** The User Guide defines `tr` as present "in such low
concentrations that it could not be quantified", and for its own recipe
calculations states that "Trace values (tr) were converted to 0". We follow the
table's own convention and keep the flag so Stage 6 can test other choices.

**Brackets -> keep the value, flag it.** The User Guide: values in square
brackets "are of lower quality, either because of doubtful data, a different
analytical method, definition or expression". For some columns the bracket has
a specific meaning, recorded in the column `bracket_may_mean`:

| Column | A bracketed value may be |
| --- | --- |
| FIBTG | crude fibre (FIBC), which underestimates dietary fibre |
| FAT | fat by continuous (Soxhlet) extraction (FATCE), which underestimates fat |
| PHYTCPP | phytate by direct or indirect precipitation (PHYTCPPD, PHYTCPPI) |
| NIAEQ | preformed niacin only (NIA) |
| CARTBEQ, VITE, FOL | beta-carotene only, alpha-tocopherol only, sum of folate vitamers |

We do not drop bracketed values because that would remove most indigenous
foods from the analysis. We do not treat them as equal to unbracketed values
either. The flag travels with every value.

**Blank -> missing.** The FAO/INFOODS checking guidelines (2012, section 3.2)
say missing values should never be recorded as 0 without evidence. A blank is
"no data", which is different from "none present". Blanks are simply not rows
in the long table and are empty cells in the wide tables.

### A trap worth knowing

The INFOODS tagname for sodium is `NA`. pandas reads the text "NA" as a missing
value by default. Every reader in this package sets `keep_default_na=False` for
that reason, and a test (`test_sodium_tagname_survives`) guards it.

## 3. Making the two sources comparable

**Tagnames.** WAFCT tagnames are used as the standard. USDA tagnames are mapped
in `data/reference/tagname_harmonisation.csv` (48 rows). Only USDA nutrients
listed there enter the table. The code checks that each USDA unit is the unit
the table expects before converting, so a unit change at USDA cannot pass silently.

**Units.** g, mg, mcg, kcal, kJ. One conversion was needed: USDA reports amino
acids in g, WAFCT reports tryptophan in mg, so USDA amino acids are multiplied by 1000.

**Carbohydrate.** USDA reports total carbohydrate by difference (CHOCDF), which
includes fibre. WAFCT reports available carbohydrate by difference (CHOAVLDF),
which does not. For USDA foods we add `CHOAVLDF = CHOCDF - FIBTG`, marked as derived.

**Energy.** USDA energy uses food-specific Atwater factors with no fibre term.
WAFCT uses general factors including fibre (User Guide, Table 5: protein 4,
fat 9, available carbohydrate 4, fibre 2, alcohol 7 kcal/g). For USDA foods
`ENERC_KCAL` is recalculated with the WAFCT factors and USDA's own figure is
kept as `ENERC_KCAL_USDA`. So `ENERC_KCAL` means one thing throughout.

**Not merged on purpose.** USDA vitamin B6 (VITB6A) and WAFCT vitamin B6
(VITB6C) stay separate tagnames. USDA niacin is preformed niacin (NIA), not the
niacin equivalents (NIAEQ) that WAFCT also gives.

**Dry-matter basis.** `value_dm = value x 100 / (100 - WATER)`. A flour at 10 g
water and a fresh fruit at 70 g water cannot be compared per 100 g as eaten.
The fresh-weight column is the one to use for a recipe by weight. The
dry-matter column is the one to use when ranking foods against each other.

## 4. Matching WAFCT foods to USDA foods

**Why.** WAFCT 2019 has no amino acids except tryptophan. Protein quality
(Stage 3) needs lysine, the sulphur amino acids and the rest from USDA.

**Which foods.** 221 WAFCT foods: cereals, starchy roots and tubers, legumes,
fruits, nuts and seeds; with a scientific name (this drops breads, biscuits and
breakfast cereals); not cooked and not calculated from a recipe.

**How.** `data/reference/match_rules.csv` holds 87 hand-written rules. A rule
names a food group, a pattern for the scientific name, a pattern for the food
name, and the exact USDA description. Rules are tried top to bottom and the
first that fits wins. The pipeline fails if a USDA description is not found
exactly once. Nothing is matched by text similarity, because a similarity score
cannot be defended in an interview and a written rule can.

**Quality grades** (adapted from the FAO/INFOODS Guidelines for Food Matching, v1.2, 2012):

| Grade | Meaning | Foods |
| --- | --- | --- |
| A | same species, same form | 77 |
| B | same species; form, variety or processing differs or is not stated | 74 |
| C | a different but related species, used as a proxy | 36 |
| none | no acceptable counterpart in Foundation Foods or SR Legacy | 34 |

161 of the 221 foods end up with a full 18-amino-acid profile from USDA
(A 65, B 60, C 36). 60 do not.

**The audit caught two real errors.** The first version of the matcher used
"contains" for the scientific name. The pattern `Carica` (papaya, *Carica
papaya*) also caught fig (*Ficus carica*), and `Sesam` caught false sesame
(*Ceratotheca sesamoides*). The pattern must now match from the first letter of
the name, and a test covers it. This is the argument for an audit table: both
errors were found by reading it, not by any automatic check.

**How amino acids will be carried over (Stage 3).** Per gram of protein, not
per 100 g of food. The match table shows why: the column
`protein_dm_ratio_wafct_to_usda` is often far from 1 (pearl millet flour 0.68).
The INFOODS guideline asks for the same adjustment when protein differs by more than 10%.

## 5. Checks

Two levels. `must_pass` checks are about our reading of the files and stop the
pipeline. `review` checks are about the foods and are listed for a person.

| Check | Level | Tested | Flagged |
| --- | --- | --- | --- |
| one value per food and tagname | must_pass | 52,048 | 0 |
| one unit per tagname | must_pass | 78 | 0 |
| values within 0 and the physical maximum for the unit | must_pass | 52,048 | 0 |
| recalculated sum of proximates equals the printed one | must_pass | 1,027 | 0 |
| sum of proximates within 97 to 103 g (preferred) | review | 1,092 | 24 |
| sum of proximates within 95 to 105 g (acceptable) | review | 1,092 | 12 |
| recalculated energy equals printed energy | review | 1,027 | 1 |
| ash is at least the sum of minerals | review | 1,096 | 2 |
| saturated + mono + poly fatty acids do not exceed fat | review | 1,072 | 2 |

Ranges for the sum of proximates are from the FAO/INFOODS checking guidelines
(2012), after Greenfield and Southgate (2003).

**Reading the flags.** None of the 221 candidate WAFCT foods is flagged. The
sum-of-proximates flags are 13 meats, 9 fish and two salts (baking soda and
potash). For meat and fish the table sets carbohydrate to zero instead of
calculating it by difference, so the sum is free to leave 100. The one energy flag is `01_102` (fermented millet porridge):
the table prints 69 kcal but its own components give 49 kcal. Two USDA foods
have small inconsistencies (yam: minerals exceed ash by 0.10 g; baobab powder:
fatty acids exceed fat by 0.11 g). Nothing was changed. The flags are in
`validation_issues.csv`.

**An honest limit of the sum-of-proximates check.** In both tables carbohydrate
is calculated by difference, so the sum is close to 100 by construction. For
plant foods this check mostly proves that we read the columns correctly. It
does not prove the laboratory values are right.

## 6. What Stage 1 already tells us about the dissertation

- **African star apple is in the table** (`05_053`, fruit, raw): water 70.7 g,
  vitamin C 127 mg, fibre `[3.1]` g, phytate `[275]` mg, zinc `[0.98]` mg per
  100 g. Fibre is bracketed, which for this column means crude fibre: the same
  method as the dissertation, and not comparable with the dietary fibre values
  of wheat (2.8 g) and pearl millet (9.0 g) in the same column.
- **The table entry is fresh fruit, the dissertation used pulp flour.** On a
  dry-matter basis the star apple vitamin C is 127 / 0.293 = 433 mg per 100 g,
  before any drying or baking loss.
- **No malted pearl millet.** The table has whole grain (`01_017`, phytate
  401 mg), decorticated grain and flour with bran removed (`01_063`, phytate
  225 mg). Malting lowers phytate, so table values should over-predict it.
- **Pearl millet varieties differ widely.** The 14 single-variety records from
  Burkina Faso report phytate from `[491]` to `[1300]` mg, all bracketed. This is the spread
  the Monte Carlo in Stage 6 has to respect.
- **USDA has no pearl millet.** Its "Millet, raw" is proso millet (*Panicum
  miliaceum*). Amino acids for pearl millet can only come from that proxy.
- **USDA has no phytate at all.** Phytate comes only from WAFCT, where 148 of
  the 221 candidates have a value (25 of them bracketed).
- **The same food differs between tables.** White wheat flour, dry-matter
  basis, WAFCT against USDA: protein 11.85 against 11.73 g, but iron 2.28
  against 1.33 mg and zinc 0.57 against 0.79 mg. This is why WAFCT is the
  primary source for everything it reports and USDA supplies only what is missing.

## 7. Decisions that are yours

1. **Grade C proxies.** Pearl millet, Bambara groundnut, egusi (*Cucumeropsis*),
   cocoyam, African rice, benniseed, sycamore fig and orange take amino acids
   from a related species. Accept, accept for sensitivity analysis only, or reject.
2. **Bracketed fibre.** Use crude fibre values as they stand, exclude them, or
   treat fibre in two classes.
3. **Wheat reference.** Proposed: WAFCT `01_043` (white, unfortified) for all
   reported nutrients, USDA SR Legacy `169761` for the amino acid pattern.
4. **Data in the repository.** The raw files and processed tables are not
   committed. FAO allows reuse for research and non-commercial purposes with
   acknowledgement, which is narrower than an MIT licence. The code rebuilds
   everything, so nothing is lost. Say if you want the processed tables committed.

## 8. Questions to be ready for

- *Why is a blank not zero?* Because the table distinguishes "not measured" from
  "measured as nil", and treating unknown phytate as zero would make a food look
  better than the evidence allows.
- *Why keep bracketed values?* Dropping them removes indigenous foods, which
  are exactly the foods with weaker data. Keeping the flag lets every later
  result be recomputed without them.
- *Why recalculate USDA energy?* Two energy values are only comparable if the
  same conversion factors produced them.
- *Why dry matter?* Moisture is the largest single difference between a fresh
  fruit and a flour, and it is not a nutritional difference.
- *How do you know the reader is right?* Every cell is classified and counted
  (59,624 = 1,028 x 58), the recalculated sum of proximates equals the printed
  one for all 1,027 foods where it can be computed, and spot values are tested
  against the workbook.

## References

FAO/INFOODS. 2012. *Guidelines for Checking Food Composition Data prior to the
Publication of a User Table/Database, Version 1.0.* FAO, Rome.

FAO/INFOODS. 2012. *Guidelines for Food Matching, Version 1.2.* FAO, Rome.

Greenfield, H. & Southgate, D.A.T. 2003. *Food composition data: production,
management and use.* 2nd ed. FAO, Rome.

Vincent, A. et al. 2020. *FAO/INFOODS Food Composition Table for Western Africa
(2019) User Guide & Condensed Food Composition Table.* Rome, FAO.

U.S. Department of Agriculture, Agricultural Research Service. *FoodData
Central.* SR Legacy (2018), Foundation Foods (October 2026).
