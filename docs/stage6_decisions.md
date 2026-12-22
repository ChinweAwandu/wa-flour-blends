# Stage 6: uncertainty

Run: `python -m flourblend.uncertainty` (about 20 minutes on two cores). Code: `src/flourblend/uncertainty.py`.
Tests: `tests/test_uncertainty.py`. Outputs: `data/processed/stage6_*.csv`,
`reports/figures/stage6_constraint_sensitivity.png`, `reports/figures/stage6_monte_carlo.png`.

## The two questions

1. **Constraints.** Stage 4's constraints were my picks (wheat at least 60%, any other flour at most 25%,
   oilseeds at most 10%, energy within ±10% of wheat, phytate ratios no worse than wheat's). How much does
   the answer depend on them?
2. **Table values.** Every composition value is one number for a food whose real composition varies.
   If the values were somewhat different, would Stage 4 still pick the same blend, and would that blend
   still give the same gains?

"The answer" is Stage 4's two headline blends:

- **A**, the blend that wins the most weightings of the three objectives: wheat 60%, soya 25%, black cowpea
  11.7%, fermented locust bean 3.3%;
- **B**, the blend that wins at equal weights: wheat 60%, soya 25%, locust bean 13.6%, cowpea 1.4%.

## A faster solver for the same model

A Monte Carlo needs about 800 linear programmes per draw. PuLP with CBC takes 0.29 s for one (it writes
files and starts a program each time), so the same model is written in matrix form and solved with HiGHS
through `scipy.optimize.linprog`. Nothing else changes. Checks (all in the tests):

- the four single-objective optima agree with PuLP's to 1e-5;
- the full 30 × 30 front reproduces Stage 4's blends A and B exactly, and A's share of weightings (36.4%);
- the numpy evaluation used inside the front agrees with Stage 4's `evaluate` to 1e-12.

One numerical guard was needed: the bisection that finds the lowest feasible phytate index stops at the
edge of feasibility, where an LP with a different objective can be judged infeasible by rounding. The
front now starts a relative 1e-6 above that edge. It does not change the Stage 4 picks (test).

## 1. Constraints, one at a time

Each constraint was moved alone, the whole front retraced (30 × 30 grid, as in Stage 4) and A and B
picked again by the Stage 4 rules. 24 settings in all (`stage6_constraint_sensitivity.csv`).

| Constraint | Values tried | Blend A |
|---|---|---|
| Wheat floor | 50, 55, 65, 70, 75, 80% | same three flours up to 70%; at 75 and 80% cowpea drops out (soya + 0.2% locust bean) |
| Cap on any flour | 15, 20, 30, 35% | same three flours from 20 to 35%; at 15% sweet apple joins (7.2%) |
| Cap on oilseeds | 5, 15, 20, 25% | unchanged |
| Energy band | ±5, 15, 20% | unchanged |
| Phytate cap (index) | 0.75, 1.25, 1.5 | 0.75: locust bean 10%, cowpea 5%; above 1: locust bean drops out (soya 25, cowpea 15) |
| Locust bean cap | 10, 5, 0% | unchanged at 10 and 5%; without it: soya 25, cowpea 5.6, sweet apple 9.4 |

What this shows:

- **Wheat sits on its floor in every setting.** Whatever the floor is, the optimiser uses exactly that
  much wheat. The floor is still the single most influential number: A's protein-quality gain goes from
  +251.6% at 50% wheat to +174.2% at 80%, and its fibre gain from +329.0% to +141.4%.
- **Soya is in blend A in all 24 settings, cowpea in 22, locust bean in 19.** Soya is at its share cap in
  every setting except 75% and 80% wheat, where it takes nearly all of what is left (24.8% and 19.8%).
- **The gains stay large**: +174.2% to +268.3% quality-adjusted protein, +141.4% to +329.0% fibre against
  100% wheat flour across all 24 settings.
- **The oilseed cap and the energy band never bind for A.** They can be left as they are.
- **Locust bean is optional.** Without it, A gives +213.2% protein quality and +261.5% fibre, against
  +239.3% and +268.2% with it. Since locust bean is a pungent condiment, dropping it costs little.
- **A sits exactly on the phytate cap** (index 1.000, Stage 4). Tightening the cap to 0.75 gives wheat 60%,
  soya 25%, locust bean 10%, cowpea 5%: +210.6% protein quality, +253.6% fibre, and a margin of 25% on
  the phytate ratios. This matters for the next section.

## 2. Monte Carlo on the composition values

### How uncertain is a table value?

No table says, so it is estimated from the data in two ways (`stage6_composition_spread.csv`):

- **Cultivar spread (narrow).** WAFCT contains 41 single-variety records ("n=1": one cultivar from one
  study) for 7 species, set aside in Stage 2. The pooled within-species SD of log(value) on a dry-matter
  basis measures how much one cultivar differs from another. WAFCT fills gaps in such records by copying
  one value to every cultivar (zinc in all 14 pearl millet cultivars is identical, for example), which
  would look like no variation, so a species-nutrient group is used only if at least 75% of its values
  differ.
- **Between tables (wide).** For the 77 foods matched to the same USDA food (grade A in Stage 1), the
  spread of log(WAFCT / USDA), as a robust SD (interquartile range / 1.349). This mixes cultivar,
  country, laboratory and method differences, and some USDA foods are fortified, so it is an upper view.
  The wide scenario takes the larger of the two for each nutrient. Phytate has no USDA counterpart; its
  wide value is twice its cultivar value (my pick).
- **Amino acids** (per gram of protein) use Stage 3's tryptophan cross-check: WAFCT's own tryptophan
  against the carried-over USDA value for 109 foods. Tryptophan is hard to measure, so this probably
  overstates the uncertainty of the other amino acids.

| Nutrient | Narrow, ± one SD | Wide, ± one SD | Narrow based on |
|---|---|---|---|
| Protein | 16.8% | 16.8% | 38 records |
| Fibre | 9.2% | 35.5% | 25 records |
| Fat | 17.7% | 46.5% | 34 records |
| Iron | 40.9% | 86.7% | 14 records |
| Zinc | 3.8% | 35.8% | 11 records |
| Phytate | 24.9% | 56.1% | 25 records |
| Energy | 1.9% | 3.3% | 41 records |
| Amino acids per g protein | 40.8% | 40.8% | 109 food pairs |

(± one SD here is e^SD − 1 of the lognormal factor.)

### How the draws were made

For each draw, every nutrient of every candidate flour (wheat included) is multiplied by its own lognormal
factor with median 1. Amino acids are drawn per gram of protein and then multiplied by the drawn protein,
so they move with protein. The share caps stay as in Stage 4: they are design rules, and a drawn fat value
must not move soya across the oilseed line. The front is retraced for every draw (20 × 20 grid, which picks
the same A as the 30 × 30 grid and a B that differs by 0.3% of the blend, `stage6_grid_check.csv`), and A
and B are picked by the Stage 4 rules. 500 draws per scenario, seed 20261221. Both scenarios use the same
random numbers, so they differ only in the spreads; protein and amino acids have the same spread in both,
which is why the gains of the fixed blends in protein quality are identical in the two scenarios.

### Results (`stage6_monte_carlo_summary.csv`)

| | Cultivar spread | Wide spread |
|---|---|---|
| Fronts that could be traced | 500 of 500 | 500 of 500 |
| Wheat at its 60% floor in blend A | 100% | 100% |
| Soya in blend A | 97.6% | 74.2% |
| Cowpea in blend A | 85.2% | 50.0% |
| Locust bean in blend A | 53.4% | 47.8% |
| Sweet apple in blend A | 9.0% | 23.0% |
| Pearl millet in blend A | 1.0% | 4.0% |
| African star apple in blend A | 0% | 0% |
| Blend A within 5% of Stage 4's A | 57.0% | 16.2% |
| Part of blend A that differs, median | 3.3% | 15.0% |
| Stage 4's A held fixed: protein-quality gain, median [5th, 95th percentile] | +211.0% [+87.2, +486.4] | +211.0% [+87.2, +486.4] |
| Stage 4's A held fixed: fibre gain | +266.1% [+216.9, +325.5] | +268.3% [+124.8, +527.7] |
| Stage 4's A still within every constraint | 53.6% | 52.2% |
| Stage 4's B still within every constraint | 90.0% | 76.4% |

The most frequent family of blend A is soya + cowpea without locust bean (39.6% of draws, cultivar
spread), then Stage 4's soya + cowpea + locust bean (39.2%).

### What this means

1. **The direction is robust, the exact percentages are not.** Soya, then cowpea, are the core of the
   answer in both scenarios; the exact Stage 4 blend comes back within 5% in 57% of draws at cultivar
   spread and 16% at the wide spread. Report blend A as "about 25% soya and 10 to 15% cowpea with 60%
   wheat", not as 25.0 / 11.7 / 3.3.
2. **The gains are robust.** Held fixed, Stage 4's blend A improves both protein quality and fibre over
   wheat in every one of the 1,000 draws; even the 5th percentile is +87% protein quality and +125% fibre.
3. **A's phytate claim is not robust.** A was built to sit exactly on "phytate ratios no worse than
   wheat's", so with uncertain values it meets that rule only about half the time (53.6%, 52.2%); every
   failure in the draws is this one constraint. B, which has a 36% margin (index 0.641), meets it in 90.0%
   and 76.4% of draws. If mineral bioavailability is a claim you want to make, choose a blend with a
   margin: B, or the phytate-cap-0.75 blend from section 1.
4. **The dissertation flours stay off.** African star apple is never in blend A; pearl millet in at most
   4.0% of draws. Stage 4's finding holds under both spreads.
5. **Locust bean is the least certain ingredient** (in about half the draws), which agrees with section 1:
   it can be dropped at small cost.

## Limitations

- Nutrients are drawn independently. In real flours protein, amino acids and phytate are correlated
  (a high-protein cultivar often has more phytate); ignoring that widens some outcomes and narrows others.
- The cultivar spread rests on 7 species and, for iron and zinc, on 14 and 11 records. The zinc estimate
  (3.8%) is probably too low; the wide scenario covers that.
- The wide phytate spread (twice the cultivar spread) is my pick; no second source exists in these tables.
- Stage 5 showed that processing (malting, soaking, baking) changes phytate and vitamins in one direction,
  not at random. That is a bias, not noise, and no Monte Carlo on table values can represent it.
- The amino acid spread comes from tryptophan, which is hard to measure; it likely overstates the
  uncertainty of lysine, the amino acid that decides protein quality here.

## Decisions made without asking (defaults)

1. HiGHS instead of CBC, after checking they agree.
2. Two spreads instead of one, so the answer is shown for a narrow and a wide view.
3. Share caps fixed per flour in the Monte Carlo (design rules, not measured values).
4. 500 draws per scenario. The share of draws with a flour in A has a standard error of at most 2.2
   percentage points at this size.
5. A 20 × 20 grid inside the Monte Carlo, checked against Stage 4's 30 × 30.
6. "Same blend" means differing in at most 5% of the blend's make-up.

## Questions to be ready for

- *Your optimum sits on a constraint. Is that a problem?* It is what linear programmes do: the best point is
  on the boundary. It becomes a problem when the boundary is a claim you will make (here, "no worse than
  wheat for iron and zinc absorption") and the inputs are uncertain. That is why I would report a blend with
  a margin.
- *Why not a single best estimate of the uncertainty?* Because the data to make one do not exist. Two
  defensible spreads from the data themselves, with the conclusions that hold under both, are more honest.
- *Why lognormal?* Composition values are positive and their spread grows with their size; on a log scale
  they are roughly symmetric.
