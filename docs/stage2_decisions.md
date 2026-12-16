# Stage 2: exploration. What was done and why

All numbers below were printed by `python -m flourblend.explore` on 2026-12-16
(Python 3.13.18, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1, scikit-learn 1.9.1,
matplotlib 3.11.2). Random steps use the fixed seed 20261216. A second run in a
fresh process reproduced all 14 tables byte for byte and all three figures
pixel for pixel.

## 1. Which foods and which nutrients

**Foods.** Start from the 221 Stage 1 candidates.

| Step | Foods left | Why |
| --- | --- | --- |
| Stage 1 candidates | 221 | uncooked plant foods with a named species |
| set aside 41 single-variety records | 180 | one cultivar from one study each (pearl millet 14, maize 6, Bambara groundnut 5, groundnut 5, soya 4, yams 7). They would count one species many times. |
| set aside 11 fortified variants | 169 | near-copies of the unfortified flour |
| drop 11 foods with a blank in a nutrient used | 158 | no value is ever filled in or estimated |
| drop 1 exact duplicate | 157 | maize meal with the same values as maize kernel |

The 41 single-variety records are not thrown away. They come back in Stage 6 as
the evidence for how much a species varies.

**Nutrients.** Of the 53 components, 18 are used. The rule was written before
looking at any result:

| Verdict | Components |
| --- | --- |
| used | 18 |
| value missing for more than 5% of foods | 19 (phytate is one of them: 102 of 169) |
| calculated from, or the same as, another component | 10 |
| zero in more than half the foods | 6 (cholesterol, retinol, vitamin D, vitamin B12, alcohol, added folic acid) |

The 18: protein, fat, fibre, ash, calcium, iron, magnesium, phosphorus,
potassium, sodium, zinc, copper, thiamin, riboflavin, niacin equivalents,
vitamin B6, vitamin C, vitamin A (RAE).

**Why available carbohydrate is left out.** On a dry-matter basis protein, fat,
fibre, ash and carbohydrate add to 100, and carbohydrate is the one calculated
by difference. Including all five would put an exact linear dependence into the
matrix. Energy is left out for the same reason: it is a weighted sum of the others.

**Why phytate is not in the PCA.** It is missing for 40% of the foods. Using it
would mean either losing those foods or inventing values. It is carried along
in every table and used in the shortlist.

## 2. Transformation

Per 100 g dry matter, then log, then standardise to mean 0 and SD 1.

- **Dry matter**, because water ranges from 4.6 to 93.1 g per 100 g.
- **Log**, because skewness of the raw values runs from 0.59 to 7.53. After the
  log it runs from -1.05 to 1.17. Half the smallest positive value of each
  nutrient is added first so that a true zero has a logarithm. This choice does
  not depend on the unit a nutrient is reported in, which `log(1 + x)` would.
- **Standardise**, so potassium in hundreds of mg does not outweigh zinc in a few mg.

## 3. Nutrients by food group

Medians per 100 g dry matter for the 169 foods (`stage2_group_summary_dry_matter.csv`
also has quartiles, range and the number of bracketed values).

| Group (foods) | Protein g | Fibre g | Iron mg | Zinc mg | Phytate mg (n) | Fat g | Vitamin C mg |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Cereals (35) | 9.8 | 7.9 | 3.8 | 2.2 | 595 (23) | 3.3 | 0.0 |
| Roots and tubers (29) | 4.8 | 11.4 | 2.9 | 1.3 | 205 (17) | 0.8 | 40.4 |
| Legumes (26) | 24.7 | 22.8 | 5.7 | 3.1 | 516 (14) | 2.5 | 0.0 |
| Nuts and seeds (28) | 16.6 | 9.0 | 5.3 | 3.4 | 358 (18) | 47.6 | 1.1 |
| Fruits (51) | 5.0 | 12.7 | 4.1 | 0.7 | 61 (30) | 1.4 | 102.9 |
| *White wheat flour* | *11.85* | *3.19* | *2.28* | *0.57* | *140* | *2.05* | *0* |

Two things to say out loud in an interview:

1. White wheat flour is a low bar for fibre, iron and zinc. Every group's median
   beats it on all three. Protein is the real constraint: only legumes and
   nuts and seeds have a median above wheat.
2. The foods richest in iron and zinc are also the richest in phytate. Total
   iron tells you little until the phytate:iron ratio is computed (Stage 3).

Fibre is bracketed (crude fibre) for 13 of 51 fruits and 8 of 28 nuts and seeds,
and for none of the cereals or tubers. Crude fibre understates dietary fibre,
so fruit fibre here is if anything too low.

A second table, `stage2_group_summary_all_foods_fresh.csv`, gives the same
statistics per 100 g as eaten for all 14 food groups of the table.

## 4. Principal component analysis

| Component | Share of variance | Variance | 95th percentile of shuffled data | Interpret? |
| --- | --- | --- | --- | --- |
| PC1 | 36.3% | 6.53 | 1.78 | yes |
| PC2 | 19.3% | 3.48 | 1.60 | yes |
| PC3 | 7.3% | 1.32 | 1.49 | no |
| PC4 | 5.8% | 1.05 | 1.40 | no |

**How many components.** Parallel analysis (Horn 1965): shuffle each nutrient
column independently 1,000 times, which keeps every nutrient's distribution but
destroys the correlations, and keep a component only if its variance exceeds
the 95th percentile of the shuffled results. Two components pass. The common
"eigenvalue above 1" rule would have kept four, two of them noise.

**What they mean.**

- **PC1, nutrient density of seeds.** Highest loadings: magnesium 0.33,
  phosphorus 0.32, niacin equivalents 0.30, zinc 0.30, protein 0.30, copper
  0.29, iron 0.28. Mean score: legumes +2.59, nuts and seeds +2.34, cereals
  -1.10, fruits -1.18, roots and tubers -1.67.
- **PC2, fresh plant tissue against storage seed.** Highest: vitamin C 0.43,
  potassium 0.41, vitamin A 0.37, ash 0.35. Lowest: protein -0.20, zinc -0.18.
  Mean score: fruits +2.00, tubers +0.93, cereals -2.32.

White wheat flour sits at PC1 -3.21, PC2 -2.98: low on both, the corner of the
plot. African star apple sits at +2.83, +2.54: high on both, which on a
dry-matter basis makes it unusual among fruits. Whole pearl millet is at +1.17, -1.77.

## 5. Clustering, and why only two groups can be trusted

Method: hierarchical clustering with Ward linkage (Ward 1963) on the 157 x 18
standardised matrix.

**Choosing the number of groups.** The rule, fixed in `choose_k` before the
results were read: the largest number of groups in which every group has a
bootstrap stability of at least 0.75.

| Groups | Silhouette | Smallest group | Least stable group (mean Jaccard) | Groups below 0.6 |
| --- | --- | --- | --- | --- |
| 2 | 0.216 | 78 | 0.854 | 0 |
| 3 | 0.207 | 25 | 0.492 | 1 |
| 4 | 0.168 | 25 | 0.527 | 1 |
| 5 | 0.149 | 12 | 0.422 | 1 |
| 6 to 10 | 0.128 to 0.155 | 5 to 12 | 0.367 to 0.469 | 2 to 6 |

**Stability** (Hennig 2007): resample the 157 foods with replacement 1,000
times, standardise and cluster each resample, and for every original group take
the best Jaccard overlap with a group of the resample. Mean overlap of 0.75 or
more is a stable group; 0.6 to 0.75 a pattern not to be over-read; below 0.6
not trustworthy.

**Result.** Two groups are stable. Three are not.

| Split | Group | Foods | Stability |
| --- | --- | --- | --- |
| 2 groups | fruits, tubers and refined cereals (C1 + C2) | 78 | 0.87 |
| 2 groups | seeds, pulses and whole grains (C3) | 79 | 0.85 |
| 3 groups | C1 refined staples | 25 | 0.49 |
| 3 groups | C2 fruits and tubers | 53 | 0.79 |
| 3 groups | C3 seeds, pulses and whole grains | 79 | 0.85 |

C3 holds all 26 legumes, all 28 nuts and seeds, 21 whole-grain cereals, and
four others (African star apple and landolphia among the fruits, tiger nut
among the tubers). C1 holds polished rice, white wheat flour, degermed maize,
cassava flours, apples, dates and grapes: below average on every one of the 18
nutrients (ash -1.4, magnesium -1.3 standard deviations).

**Sensitivity to our own choices** (adjusted Rand index against the primary
clustering; 1 is identical, 0 is chance; Hubert and Arabie 1985):

| Variant | 2 groups | 3 groups |
| --- | --- | --- |
| no log transform | 0.50 | 0.29 |
| average linkage | 0.00 | 0.00 |
| complete linkage | 0.05 | 0.84 |
| fibre left out | 0.65 | 0.63 |
| fat left out | 0.81 | 0.70 |

Read these honestly:

- Average linkage puts 156 foods in one group and one food in the other. It
  peels off outliers one at a time, which is known behaviour and no evidence
  either way.
- Complete linkage finds the same three groups (0.84) but makes the first cut
  in a different place (refined staples against the rest, 25 and 132).
- Without the log transform agreement is poor, because a few extreme foods
  then steer the result. That is the reason for the transform, not a second opinion.
- The silhouette never exceeds 0.22. Values that low mean the foods form a
  continuum with dense regions, not separate islands.

**Conclusion to defend.** The clusters describe the data; they are not a
discovery. The solid statement is the two-way split, which is the PC1 axis seen
another way. The shortlist therefore does not use cluster membership as a
criterion. It is reported for each food and nothing more.

**A caution found while testing.** Stability is necessary, not sufficient. On
simulated data, a single homogeneous group split in two reached a stability of
0.82 in one case. A stable group is one that resampling does not break, which
is not the same as a group that is real. That is why silhouette is read beside it.

## 6. Shortlist

**Why not a pass mark.** The first rule tried was "at least 1.25 times wheat on
three of the four targets". 61 of 84 species passed, including cassava with
0.29 times the protein of wheat. A rule that passes nearly everything is not a
shortlist. It failed because wheat flour is such a low bar on three of the four
targets. The rule was replaced by a ranking.

**The rule** (`explore.shortlist`):

1. **Score.** Ratio to white wheat flour of protein, fibre, iron and zinc per
   100 g dry matter; the score is the geometric mean of the four ratios. A
   geometric mean rewards being good across the board and cannot be carried by
   one extreme value.
2. **One record per species**: a record that reports phytate if there is one,
   then the fewest bracketed values, then the highest score. 165 records become 84 species.
3. **Two feasibility screens.** Phytate reported (51 species), because Stage 3
   needs it. Dry matter of at least 25 g per 100 g as listed (59 species), so
   that drying keeps at least a quarter of the weight. 32 species pass both.
4. **Top three per category** by score, plus the two dissertation ingredients
   whatever their rank. Wheat is the base flour and is not a candidate.

**The 15 shortlisted** (ratios to white wheat flour, dry-matter basis):

| Food (code) | Score | Protein | Fibre | Iron | Zinc | Phytate mg | Amino acids | Note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| *Cereals* | | | | | | | | |
| Pearl millet, whole grain (01_017) | 3.16 | 0.87 | 3.11 | 7.37 | 5.00 | 443 | C (proso millet) | dissertation ingredient |
| Teff, whole grain (01_184) | 3.05 | 1.23 | 2.75 | 3.66 | 6.99 | 1,667 | A | highest phytate on the list |
| Sorghum, whole grain (01_039) | 2.72 | 1.08 | 4.16 | 3.32 | 3.68 | 457 | A | |
| *Legumes* | | | | | | | | |
| African locust bean, fermented (03_042) | 6.07 | 3.29 | 5.36 | 7.86 | 9.80 | 74 | none | a condiment (soumbala); fat 18 g |
| Soya bean (03_008) | 5.34 | 2.91 | 8.09 | 3.78 | 9.16 | 537 | A | fat 19 g |
| Cowpea, black (03_005) | 4.30 | 1.98 | 7.54 | 2.92 | 7.80 | 682 | A | |
| *Nuts and seeds* | | | | | | | | |
| Melon seed, *Citrullus* (06_035) | 3.45 | 1.78 | 2.04 | 4.14 | 9.38 | 193 | B | fat 48 g |
| Sesame seed (06_015) | 3.44 | 1.47 | 4.72 | 5.17 | 3.88 | 944 | A | fat 57 g |
| Melon seed, *Cucumeropsis* (06_013) | 3.35 | 2.49 | 2.01 | 2.95 | 8.51 | 190 | C (watermelon seed) | fat 48 g |
| *Roots and tubers* | | | | | | | | |
| Yam, pale (02_019) | 2.02 | 0.55 | 4.93 | 1.97 | 3.16 | 81 | A | dilutes protein |
| Taro (02_015) | 2.01 | 0.67 | 3.77 | 2.06 | 3.14 | 50 | A | dilutes protein |
| Cassava, raw tuber (02_001) | 1.96 | 0.29 | 3.06 | 1.74 | 9.50 | 261 | A | dilutes protein; zinc looks high for a tuber |
| *Fruits* | | | | | | | | |
| African star apple (05_053) | 2.56 | 0.98 | 3.32 | 2.25 | 5.87 | 939 | none | dissertation ingredient; fibre, zinc and phytate bracketed |
| Shea fruit (05_044) | 1.65 | 0.47 | 4.38 | 1.94 | 1.87 | 0 | none | phytate bracketed |
| Sweet apple, *Annona squamosa* (05_045) | 1.51 | 0.48 | 6.06 | 1.33 | 1.33 | 0 | 3 of 18 | |

Next in line: lentil (4.19) and pigeon pea (3.67) among legumes, whole maize
meal (2.27) among cereals, groundnut flour (2.85) among seeds, sweet potato
(1.92) among tubers, tamarind (1.21) among fruits.

**What the shortlist says.**

- Protein comes from legumes and seeds only. No cereal, tuber or fruit on the
  list raises protein much, and the three tubers lower it.
- The three seeds are oilseeds at 48 to 57 g fat per 100 g dry matter. A
  full-fat seed meal changes dough behaviour and energy, so Stage 4 needs a
  tighter maximum share for them.
- Fruit pulps other than star apple score 1.5 to 1.7: fibre, and little else.
- Star apple pulp has 6.7 times the phytate of wheat flour per 100 g dry matter
  (939 against 140 mg, bracketed). Its zinc advantage may not survive Stage 3.

## 7. What the rules cost

- **The phytate screen removes 33 species.** Eight of them would have outranked
  the third-placed food of their category: black fonio, white bean, false
  sesame, benniseed, pumpkin seed, breadfruit, akee and baobab pulp. Bambara
  groundnut (score 3.74) and African yam bean (3.11) are lost too. These are
  some of the most characteristically West African foods in the table, and
  they drop out because the table has no phytate value for them, not because
  they are poor.
- **The dry-matter screen removes 25 species**, mostly watery fruits.
  Carambola (score 3.09, 8.8 g dry matter) is the highest-scoring one.
- **Fresh fruit on a dry-matter basis assumes drying loses nothing.** For
  vitamin C that is false. Vitamin C is not one of the four targets, so it does
  not affect the ranking, but it matters for Stage 5.
- **The score uses total iron and zinc.** Bioavailability enters in Stage 3.
  The ranking will change there.

## 8. Decisions that are yours

1. **What "indigenous" means.** The shortlist is not filtered by where a crop
   comes from. Soya bean, cassava, taro, teff and sweet apple are on it and are
   not native West African crops. If you mean native crops only, I add a
   sourced origin table and the list is re-ranked. If you mean "grown and eaten
   in West Africa", the list stands. An interviewer will ask this.
2. **Foods without phytate.** Keep the screen, or let Bambara groundnut, black
   fonio and baobab in without a bioavailability estimate, or allow phytate
   from published literature as a third data source.
3. **Three per category, and the 25 g dry-matter line.** Both are my picks.
   Either can change in `explore.py` with one number.
4. **Fermented locust bean.** It ranks first among legumes but is used as a
   condiment in small amounts. Keep it as a flour candidate or not.

## 9. Questions to be ready for

- *Why log-transform before PCA?* Nutrient contents are right-skewed. Without
  the log, a handful of extreme foods define the components.
- *Why two components?* Parallel analysis: only two have more variance than
  shuffled data.
- *How many clusters are there?* Two that survive resampling. A third is
  visible but its membership changes when the foods are resampled (0.49), so I
  describe it and do not rely on it.
- *Why does average linkage disagree completely?* It isolates single outliers,
  so its two-group cut is 156 and 1. That is a property of the method.
- *Why a geometric mean?* Ratios multiply. A food at 14 times wheat on iron and
  0.3 times on protein should not outrank one that is 3 times on everything.
- *Why is your own dissertation fruit on the list by rule and not by choice?*
  Both: it ranks first among fruits that pass the screens, and it would have
  been added anyway for Stage 5. The table says which reason applies.

## Figures

`reports/figures/stage2_nutrients_by_group.png`. Protein, fibre, iron, zinc and
phytate per 100 g dry matter for the 169 foods by category; one point per food,
black tick at the median, dashed line at white wheat flour (which is not drawn
as a point). Iron, zinc and phytate on a log axis; open markers at "0" are foods
reporting zero. Points per panel: 168, 168, 168, 165 and 101.

`reports/figures/stage2_pca.png`. (a) The 157 foods on PC1 and PC2. (b) Loadings
of the 18 nutrients on both components.

`reports/figures/stage2_clusters.png`. (a) Mean standardised content of each
nutrient in the three Ward clusters. (b) Foods per category and cluster.
(c) Bootstrap stability for the two-group and three-group cuts, 1,000 resamples.

## References

Hennig, C. 2007. Cluster-wise assessment of cluster stability. *Computational
Statistics & Data Analysis* 52(1): 258-271.

Horn, J.L. 1965. A rationale and test for the number of factors in factor
analysis. *Psychometrika* 30(2): 179-185.

Hubert, L. & Arabie, P. 1985. Comparing partitions. *Journal of Classification*
2: 193-218.

Rousseeuw, P.J. 1987. Silhouettes: a graphical aid to the interpretation and
validation of cluster analysis. *Journal of Computational and Applied
Mathematics* 20: 53-65.

Ward, J.H. 1963. Hierarchical grouping to optimize an objective function.
*Journal of the American Statistical Association* 58(301): 236-244.
