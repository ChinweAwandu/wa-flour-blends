# Stage 3: nutrition science layer. What was done and why

All numbers below were printed by `python -m flourblend.nutrition` on 2026-12-16.
A second run in a fresh process reproduced every table and both figures exactly.
Every reference value lives in one place, at the top of `src/flourblend/nutrition.py`,
and is also written to `data/processed/stage3_reference_values.csv`.

Stage 2 left the totals. Stage 3 asks three better questions:

1. How much of the iron and zinc can the body absorb? Phytate molar ratios.
2. How good is the protein, not just how much? Amino acid score.
3. How much nutrition per unit of energy? Nutrient density per 100 kcal.

## 1. Reference values and where each was checked

| Quantity | Value | Source | How it was checked |
| --- | --- | --- | --- |
| Phytate:iron molar ratio | below 1, preferably below 0.4 | Hurrell & Egli 2010 | Not read in full: the publisher page would not open. The same thresholds are stated in Nielsen et al. 2013, read in full. |
| Phytate:zinc molar ratio | below 5 high, 5 to 15 moderate, above 15 low availability; about 50%, 30%, 15% absorbed | FAO/WHO 2004, *Vitamin and mineral requirements in human nutrition*, Tables 54 and 55 | Read in the FAO online edition. |
| Ascorbic acid:iron molar ratio | 2:1 with low to medium inhibitors; above 4:1 with high inhibitors | Teucher, Olivares & Cori 2004 | Read in full. |
| Amino acid scoring patterns | see table below | FAO 2013, *Dietary protein quality evaluation in human nutrition*, Food and Nutrition Paper 92 | The FAO PDF would not open. The values were taken from Gaudichon 2024 (Table 1, citing FAO 2013) and agree with the 2007 WHO/FAO/UNU patterns in Millward 2012 (Table 1). Both were read in full. |
| Reference intakes | protein 50 g, iron 22 mg, zinc 14 mg per day | Codex Guidelines on Nutrition Labelling, CXG 2-1985, section 3.4.4.1 | Read in a copy of the Guidelines (revised 2011, amended to 2017). |
| Reference energy intake | 2000 kcal per day | same Guidelines, footnote to section 3.4.4.2 | as above |
| Dietary fibre | 25 g per day | WHO 2023, *Carbohydrate intake for adults and children: WHO guideline* | From WHO's announcement of the guideline. The guideline PDF itself was not opened. |
| Molar masses | phytic acid 660.04, Fe 55.845, Zn 65.38, ascorbic acid 176.12 g/mol | standard atomic weights | Phytate is counted as phytic acid (IP6). That is how WAFCT's preferred method (AOAC 986.11) reports it: the User Guide says the method assumes "all phosphate is present as the IP6 form". |

**Amino acid scoring patterns (FAO 2013), mg per g protein**

| Pattern | His | Ile | Leu | Lys | SAA | AAA | Thr | Trp | Val |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Child 6 months to 3 years | 20 | 32 | 66 | 57 | 27 | 52 | 31 | 8.5 | 43 |
| Older child, adolescent, adult | 16 | 30 | 61 | 48 | 23 | 41 | 25 | 6.6 | 40 |

SAA is methionine plus cysteine; AAA is phenylalanine plus tyrosine.

**Which pattern.** The older child and adult pattern is used throughout, because
a biscuit is not a food for children under three. Both scores are in
`stage3_food_indices.csv`. The young-child pattern is stricter, so every score
is lower with it (wheat flour 0.46 against 0.39).

**Which iron and zinc reference.** Codex gives two values for each: iron 14 mg
(15% absorption) or 22 mg (10%), and zinc 11 mg (30%) or 14 mg (22%). The
higher values belong to diets based on cereals, roots or tubers with little
animal protein, which is what these flours make. Using the lower values would
make every food look about 1.5 times richer in iron and 1.3 times in zinc.

## 2. Phytate molar ratios

`ratio = (phytate mg / 660.04) / (iron mg / 55.845)`, and likewise for zinc with 65.38.
The units cancel, so fresh weight, dry matter or a blend all give the same ratio.

**Coverage.** 102 of the 169 analysis foods report phytate. The other 67 get no
ratio, never a zero.

| Phytate:iron | Foods |
| --- | --- |
| below 0.4 | 12 |
| 0.4 to 1 | 3 |
| above 1 | 87 |

| Phytate:zinc | Foods |
| --- | --- |
| below 5 (high) | 24 |
| 5 to 15 (moderate) | 29 |
| above 15 (low) | 49 |

Median by group (foods with phytate): cereals 12.76 and 29.09, legumes 7.09 and
14.59, nuts and seeds 7.27 and 12.87, roots and tubers 6.51 and 11.74, fruits
1.93 and 5.78 (phytate:iron and phytate:zinc).

**What to say about the iron threshold.** Of the 15 foods below 1, thirteen are
fruits with little or no phytate; the other two are taro (0.90) and fermented
locust bean (0.35). Every cereal and every seed with phytate data is above 1,
every legume except fermented locust bean, and white wheat flour itself (5.20). The threshold describes a meal you want, not a raw
flour you start from. In Stage 4 the phytate:iron ratio is therefore best read
against wheat, not against 1.

**White wheat flour:** phytate:iron 5.20, phytate:zinc 24.37 (low zinc availability).

**African star apple:** phytate:iron 15.51 and phytate:zinc 27.80, both worse than
wheat. The phytate value (275 mg per 100 g fresh) is bracketed: it was measured by
a precipitation method, not the preferred anion-exchange method. The fruit also has
an ascorbic acid:iron ratio of 26.85, well above the 4:1 that Teucher et al.
say overcomes high inhibitors. But the same paper: "AA is virtually destroyed
during the baking process." So in the raw fruit the vitamin C could offset the
phytate; in a biscuit it almost certainly cannot. Stage 5 must face this.

## 3. Amino acid score

**Method.**

1. Take the essential amino acids of the matched USDA food (Stage 1 match table).
2. Divide by USDA's protein to get mg per g protein. Amino acids are carried over
   per gram of protein, not per 100 g of food, because protein content differs
   between the two tables more than the make-up of a species' protein does. This
   is the adjustment the FAO/INFOODS matching guidelines ask for.
3. Divide by the scoring pattern. The lowest of the nine ratios is the score;
   its amino acid is the limiting one.

**This is the amino acid score, not PDCAAS or DIAAS.** Neither source reports
digestibility, and true digestibility needs ileal data that public composition
tables do not hold. Every score here is an upper bound on protein quality.

**Coverage.** 109 of 169 foods have a complete USDA profile: 53 grade A matches,
39 grade B, 17 grade C (proxies). The other 60 get no score.

**Limiting amino acid by food group**

| Group | Lysine | Sulphur AA | Leucine | Valine | Tryptophan | Median score |
| --- | --- | --- | --- | --- | --- | --- |
| Cereals | 31 | 0 | 0 | 0 | 0 | 0.55 |
| Roots and tubers | 12 | 0 | 9 | 0 | 0 | 0.80 |
| Legumes | 0 | 17 | 0 | 2 | 0 | 1.10 |
| Nuts and seeds | 18 | 0 | 0 | 0 | 0 | 0.75 |
| Fruits | 3 | 7 | 9 | 0 | 1 | 0.53 |

This is the textbook picture, recovered from the data: cereals are short of
lysine and legumes of sulphur amino acids, so each covers the other's gap. The
one thing worth noticing is that oilseeds are lysine-limited like cereals, so
they cannot do the legumes' job.

**Shortlisted foods**: wheat 0.46 (lysine); pearl millet 0.40, sorghum 0.45,
teff 0.59 (all lysine); soya bean 1.39 (valine); black cowpea 1.10 (sulphur AA);
both melon seeds 0.65 and sesame 0.67 (lysine); yam 0.80 and taro 0.93 (lysine),
cassava 0.47 (leucine). No score for fermented locust bean, star apple, shea
fruit or sweet apple: USDA has no amino acids for them.

**How far to trust the carried-over amino acids.** WAFCT reports tryptophan
itself, so it can be compared with USDA's tryptophan per gram of protein for the
same 109 foods:

- median difference -4.0% (interquartile range -25.1% to +18.8%)
- 51 of 109 within 20%
- Spearman correlation 0.40

On average the two tables agree; for a single food they often do not. Sesame
(15.2 against 21.9 mg/g) and cassava (9.2 against 14.0) are examples. Tryptophan
is never the limiting amino acid in a shortlisted food, so the scores above do
not change, but this spread is the best available estimate of how uncertain a
carried-over amino acid is. Stage 6 will use it.

## 4. Nutrient density per 100 kcal

For protein, fibre, iron and zinc: the amount per 100 kcal as a percentage of the
daily reference value, each capped at 100% (the convention of the Nutrient Rich
Foods index, Drewnowski 2009), then averaged. That average is **NDS4**.

100 kcal is 5% of a 2000 kcal day, so NDS4 = 5 means the food supplies these four
nutrients exactly in proportion to its energy. The table also gives NDS4 / 5,
where 1 means "in proportion to energy".

| Food | Protein | Fibre | Iron | Zinc | NDS4 | NDS4 / 5 |
| --- | --- | --- | --- | --- | --- | --- |
| White wheat flour | 5.91 | 3.18 | 2.58 | 1.01 | 3.17 | 0.63 |
| Pearl millet | 5.10 | 9.86 | 18.93 | 5.05 | 9.73 | 1.95 |
| Teff | 7.58 | 9.12 | 9.84 | 7.39 | 8.48 | 1.70 |
| Sorghum | 6.67 | 13.80 | 8.96 | 3.89 | 8.33 | 1.67 |
| Locust bean, fermented | 17.65 | 15.47 | 18.42 | 9.03 | 15.14 | 3.03 |
| Cowpea, black | 13.62 | 27.91 | 8.76 | 9.21 | 14.87 | 2.97 |
| Soya bean | 16.43 | 24.57 | 9.31 | 8.87 | 14.79 | 2.96 |
| Yam | 3.65 | 17.78 | 5.77 | 3.63 | 7.71 | 1.54 |
| Sweet apple | 3.23 | 21.94 | 3.91 | 1.54 | 7.65 | 1.53 |
| Cassava | 1.83 | 10.42 | 4.80 | 10.31 | 6.84 | 1.37 |
| Taro | 4.25 | 12.91 | 5.73 | 3.43 | 6.58 | 1.32 |
| Sesame | 5.52 | 9.52 | 8.47 | 2.50 | 6.50 | 1.30 |
| Shea fruit | 2.97 | 15.05 | 5.40 | 2.05 | 6.37 | 1.27 |
| African star apple | 5.15 | 9.39 | 5.17 | 5.30 | 6.25 | 1.25 |
| Melon seed, egusi | 9.62 | 4.18 | 4.99 | 5.65 | 6.11 | 1.22 |
| Melon seed, *Citrullus* | 6.90 | 4.25 | 7.00 | 6.23 | 6.10 | 1.22 |

(Columns 2 to 5 are % of the daily reference per 100 kcal.)

White wheat flour is the only food below 1: it delivers less of these four
nutrients than its energy would justify. The oilseeds, rich per gram, fall to
about 1.2 here because their fat makes them energy-dense. Per gram and per calorie
tell different stories, which is why the task asked for this measure.

The cap at 100% never binds for these four nutrients and these foods, so here
NDS4 is a plain average.

## 5. Cereal-legume blends

Four base flours (white wheat, pearl millet, sorghum, teff) were blended with six
partners (soya bean, black cowpea, two melon seeds, sesame, fermented locust bean)
from 0 to 50% in 5% steps. Blends are mixed on a **dry-matter basis**: a share of
0.20 means 20 g of the ingredient's dry matter in 100 g of blend dry matter.
For flours at 5 to 12 g water this is within a few percent of the share by weight.

**Every quantity is summed by share before any ratio is taken.** An amino acid
score or a molar ratio is a ratio, and the score of a mixture is not the
weighted average of the scores.

**The exact share needed for a score of 1.** For each amino acid, the condition
"score at least 1" multiplies out to a straight line in the partner's share:

    (1 - s)(a_j - r_j P_a) + s(b_j - r_j P_b) >= 0

Here a_j and b_j are mg of amino acid j, P_a and P_b g of protein (per 100 g dry
matter of base and partner), and r_j the pattern value. Each line gives a smallest
s; the largest of them is the answer. It is solved exactly, not read off a grid,
and the same algebra makes the score a linear constraint in Stage 4. Checked: at
each solved share the score is 1.000000, and half a percentage point less is below 1.

| Base | Partner | Score alone | Score at 40% | Share for score 1 | Phytate:iron alone, at 40% | Phytate:zinc alone, at 40% |
| --- | --- | --- | --- | --- | --- | --- |
| Wheat | Soya bean | 0.46 | 1.18 | 25.4% | 5.20, 5.26 | 24.37, 12.19 |
| Wheat | Cowpea | 0.46 | 1.00 | 40.0% | 5.20, 7.50 | 24.37, 16.67 |
| Wheat | Melon seed, *Citrullus* | 0.46 | 0.56 | never | 5.20, 2.66 | 24.37, 6.44 |
| Wheat | Melon seed, egusi | 0.46 | 0.58 | never | 5.20, 3.34 | 24.37, 6.95 |
| Wheat | Sesame | 0.46 | 0.56 | never | 5.20, 6.43 | 24.37, 37.34 |
| Wheat | Locust bean | 0.46 | n.d. | n.d. | 5.20, 1.13 | 24.37, 4.38 |
| Pearl millet | Soya bean | 0.40 | 1.19 | 24.6% | 2.23, 3.01 | 15.40, 12.54 |
| Pearl millet | Cowpea | 0.40 | 1.01 | 39.0% | 2.23, 3.58 | 15.40, 15.29 |
| Sorghum | Soya bean | 0.45 | 1.15 | 27.3% | 5.10, 5.18 | 21.60, 14.49 |
| Sorghum | Cowpea | 0.45 | 0.98 | 42.3% | 5.10, 6.42 | 21.60, 17.85 |
| Teff | Soya bean | 0.59 | 1.17 | 24.2% | 16.92, 12.18 | 41.48, 26.89 |
| Teff | Cowpea | 0.59 | 1.01 | 38.4% | 16.92, 14.06 | 41.48, 30.26 |

(All 24 pairs are in `stage3_blend_pairs.csv`; every 5% step in `stage3_blend_lines.csv`.)

**What the blends show.**

1. **Only pulses fix protein quality.** Soya bean reaches a score of 1 at 24 to 27%,
   cowpea at 38 to 42%. Wheat plus cowpea reaches 1 at 39.97%, right at the 40%
   that the 60%-wheat rule allows.
2. **Oilseeds do not.** Melon seeds and sesame are lysine-limited themselves, so
   no share of them lifts any cereal above 0.63.
3. **Lysine stays limiting all the way to 50%.** Along wheat plus soya and wheat
   plus cowpea the second most limiting amino acid is valine throughout (its ratio
   rises from 1.00 to 1.29 with soya); the switch to sulphur amino acids as the
   limiting one does not happen in this range.
4. **Protein quality and mineral availability pull in different directions.**
   Pulses lift protein quality but do little for phytate:iron, and with wheat
   cowpea makes it worse (5.20 to 7.50). Melon seeds and fermented locust bean
   do the opposite: wheat plus 40% locust bean brings phytate:zinc from 24.37
   (low availability) to 4.38 (high), and phytate:iron to 1.13, but adds nothing
   measurable to amino acids. Sesame makes phytate:zinc worse (37.34).

That conflict is the reason Stage 4 traces a Pareto front instead of optimising
one weighted score.

## 6. Limitations

- **Amino acid score is not PDCAAS or DIAAS.** No digestibility is applied, so
  every score is an upper bound. If, as is common, legume and whole-grain protein
  is less digestible than refined wheat protein, the true advantage of the pulse
  blends is smaller than shown.
- **Amino acids are borrowed.** They come from the matched USDA food, scaled to
  WAFCT protein. Pearl millet's come from proso millet and egusi's from watermelon
  seed (grade C). The tryptophan check shows single-food disagreements of about
  25% are common.
- **Total phytate counts all inositol phosphates as IP6.** Malting, fermentation and
  baking break IP6 down to IP5, IP4 and IP3, which bind less iron. Total phytate
  then overstates the inhibition. This matters for malted millet (Stage 5).
- **Molar ratios are proxies.** They ignore calcium, polyphenols (high in sorghum
  and some legumes), and enhancers other than vitamin C.
- **The iron threshold is for meals.** Almost no raw cereal, legume or seed is
  below 1.
- **Vitamin C is for raw ingredients.** Baking virtually destroys it (Teucher et al. 2004).

## 7. Decisions that are yours

1. **Scoring pattern.** Older child and adult (my pick). Switch to the young-child
   pattern only if the product is meant for children under three.
2. **Iron and zinc references.** The low-absorption values (22 mg, 14 mg), because
   these are cereal-based diets.
3. **How Stage 4 uses phytate:iron.** Proposed: a cap at or below wheat's own value
   (5.20), not at 1, which almost no blend can meet.
4. **Foods without amino acid data** (locust bean, star apple, shea, sweet apple).
   Proposed: in Stage 4 they can enter blends, but a blend containing them gets its
   amino acid score from the other flours only, which is the same as assuming their
   protein contributes nothing. Flag it, or keep them out of protein-quality optimisation.

## 8. Questions to be ready for

- *Why a molar ratio and not mg?* Phytate binds metal ions mole for mole. 100 mg
  phytate against 1 mg iron means nothing until both are in moles.
- *Why does the score of a blend not equal the average score?* The score is a
  ratio of amino acid to protein. Mixing changes both, so you mix first and divide after.
- *Why is a pulse at 25% enough but an oilseed at 50% is not?* Soya protein holds
  74.2 mg lysine per g against the pattern's 48; melon-seed protein holds 31.3 and
  wheat 22.1. An oilseed is short of lysine itself, so it cannot cover the
  cereal's shortfall.
- *Your amino acids come from another country's foods. How do you know they apply?*
  I do not, fully. I scaled them per gram of protein and checked tryptophan, the
  one amino acid both tables report: they agree on average, but for single foods
  the difference is often about 25%. Stage 6 carries that uncertainty through.
- *Why does African star apple worsen phytate ratios when your dissertation saw
  phytate fall?* The table value is for the fresh fruit, measured by a
  lower-quality method, and is bracketed. Stage 5 compares it with what you measured.

## Figures

`reports/figures/stage3_food_profiles.png`. White wheat flour and the 15 shortlisted
foods: amino acid score with its limiting amino acid, phytate:iron and phytate:zinc
molar ratios on log axes with the threshold bands (open markers: bracketed phytate),
and nutrient density relative to energy.

`reports/figures/stage3_blend_amino_acid_score.png`. Amino acid score against the
partner's share for the four base flours and five partners with amino acid data.
Grey band on the wheat panel: shares above 40%, outside the Stage 4 rule.

## References

Codex Alimentarius Commission. *Guidelines on Nutrition Labelling*, CXG 2-1985
(revised 2011, amended to 2017). FAO and WHO, Rome.

Drewnowski, A. 2009. Defining nutrient density: development and validation of the
nutrient rich foods index. *Journal of the American College of Nutrition* 28(4):
421S-426S. https://doi.org/10.1080/07315724.2009.10718106 (not read in full)

FAO. 2013. *Dietary protein quality evaluation in human nutrition. Report of an FAO
Expert Consultation.* FAO Food and Nutrition Paper 92. Rome. (not read in full;
values taken from Gaudichon 2024 and Millward 2012)

FAO/WHO. 2004. *Vitamin and mineral requirements in human nutrition*, 2nd ed.
Chapter on zinc, Tables 54 and 55. WHO and FAO, Geneva and Rome.

Gaudichon, C. 2024. Evolution and significance of amino acid scores for protein
quality. *Frontiers in Nutrition* 11: 1437853. https://doi.org/10.3389/fnut.2024.1437853

Hurrell, R. & Egli, I. 2010. Iron bioavailability and dietary reference values.
*American Journal of Clinical Nutrition* 91(5): 1461S-1467S.
https://doi.org/10.3945/ajcn.2010.28674F (not read in full)

Millward, D.J. 2012. Amino acid scoring patterns for protein quality assessment.
*British Journal of Nutrition* 108(S2): S31-S43. https://doi.org/10.1017/S0007114512002462

Nielsen, A.V.F., Tetens, I. & Meyer, A.S. 2013. Potential of phytase-mediated iron
release from cereal-based foods: a quantitative view. *Nutrients* 5(8): 3074-3098.
https://doi.org/10.3390/nu5083074

Teucher, B., Olivares, M. & Cori, H. 2004. Enhancers of iron absorption: ascorbic
acid and other organic acids. *International Journal for Vitamin and Nutrition
Research* 74(6): 403-419. https://doi.org/10.1024/0300-9831.74.6.403

WHO. 2023. *Carbohydrate intake for adults and children: WHO guideline.* Geneva.
ISBN 978-92-4-007359-3.
