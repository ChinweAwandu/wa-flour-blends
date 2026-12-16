# Stage 4: optimisation. What was done and why

All numbers below were printed by `python -m flourblend.optimise` on 2026-12-16,
in the pinned environment of `requirements-lock.txt` (Python 3.13.18, PuLP 2.9.0
with its bundled CBC solver). A second run in a fresh process gave the same front
and both figures pixel for pixel. One full run takes about 21 seconds.

## 1. The question as a linear programme

**Decision variables.** x_i = the share of flour i in the blend's dry matter, for
white wheat flour and the 15 species shortlisted in Stage 2 (16 variables).

**Constraints**, all linear in x:

| Constraint | Value | Why |
| --- | --- | --- |
| shares add up to 1 | | it is a blend |
| wheat at least | 60% | gluten network: your brief |
| any other flour at most | 25% | no single substitute dominates; my pick |
| a flour above 20 g fat per 100 g dry matter at most | 10% | the three oilseeds are 48 to 57 g fat; full-fat seed meal changes dough handling; my pick |
| energy within | +-10% of wheat flour (360.8 to 441.0 kcal per 100 g dry matter) | still a biscuit flour, not a high-fat premix; my pick |
| phytate:iron at most | 5.20, wheat flour's own | no blend may make iron less available than wheat (Stage 3 decision) |
| phytate:zinc at most | 24.37, wheat flour's own | the same for zinc |

**Why ratio caps are linear.** "Phytate:iron at most c" is
`(sum x_i phyt_i/660.04) / (sum x_i Fe_i/55.845) <= c`. Multiply both sides by the
(positive) denominator:

    sum x_i (phyt_i/660.04 - c Fe_i/55.845) <= 0

That is one straight-line constraint. The same trick turns the amino acid score
into constraints (below).

**Cost** is left out. No reliable public source of retail flour prices for these
foods in West Africa was used, as your brief said.

## 2. Three objectives, each written so a solver can use it

1. **Protein quality: quality-adjusted protein (QAP)**, g per 100 g dry matter.
   `QAP = protein x min(1, amino acid score)`: the protein that counts once the
   limiting amino acid is taken into account, truncated at a score of 1 as PDCAAS
   is. Maximise. It is linear because the solver maximises a variable z with
   - `z <= sum x_i AA_ij / r_j` for each of the nine amino acids, and
   - `z <= sum x_i P_i` (protein).

   At the optimum z equals the smallest of these, which is exactly QAP. Wheat
   flour: 11.85 g protein x 0.46 = 5.45 g.
2. **Fibre**, g per 100 g dry matter. Maximise.
3. **Mineral bioavailability: phytate index** = the larger of (phytate:iron /
   wheat's) and (phytate:zinc / wheat's). Minimise. 1 means as bad as wheat on the
   worse of the two; 0.5 means both ratios at half wheat's or less. A bound on it,
   "index <= m", is the two ratio constraints above with c = m x wheat's.

Flours with no USDA amino acids (fermented locust bean, star apple, shea fruit,
sweet apple) contribute nothing to QAP, neither amino acids nor protein. That is
the Stage 3 decision. It understates any blend that contains them, which the
tables flag as `share_unscored_protein`.

## 3. Tracing the Pareto front

A blend is **Pareto-optimal** if no other blend is at least as good on all three
objectives and better on one. The set of such blends is the front. Every point
on it is a defensible answer; which one to choose depends on how you value the
objectives, which is a decision for people, not for the solver.

**Method: epsilon-constraint** (Haimes and colleagues, 1971; Mavrotas 2009).
Instead of adding the objectives with weights, keep one as the objective and turn
the other two into bounds:

1. For each fibre floor f and phytate cap m on a 30 x 30 grid, maximise QAP
   subject to fibre >= f and index <= m.
2. Holding that QAP, maximise fibre, so a blend that ties on protein but has less
   fibre cannot get in.
3. Remove every blend that another blend dominates.

The grid spans each objective's whole feasible range. The lowest phytate index
any feasible blend can reach is 0.2565, found by bisection, where each step is
one feasibility LP. The fibre grid runs from 8.28 to 11.74 g, the range of
fibre across the single-objective optima (the "payoff table").

**A bug the audit caught.** My first run let the fibre grid start at the fibre of
the best-protein blend (10.21 g). Low-phytate blends have less fibre than that,
so that whole end of the front was never reached, and the front stopped at an
index of 0.46 while 0.26 was achievable. The fix is the payoff-table range above.
The lesson for an interview: check that the front reaches each single-objective
optimum.

**Why not weights from the start?** A weighted sum of objectives finds only the
points on the convex hull of the front. It can never reach a blend in a dent of
the front, however the weights are set. The phytate index is also a ratio, so a
weighted sum including it is not a linear programme at all. The epsilon-constraint
method has neither problem.

**Result.** 626 of the 900 grid points were feasible. After removing duplicates
and dominated blends, **255 blends** form the front. Every one of them passes
every constraint, checked by recomputing each constraint from the shares, not by
trusting the solver.

| On the front | Range |
| --- | --- |
| Quality-adjusted protein, g per 100 g DM | 3.27 to 19.85 (wheat 5.45) |
| Fibre, g per 100 g DM | 8.28 to 11.74 (wheat 3.19) |
| Phytate index | 0.257 to 1.000 (wheat 1) |
| Amino acid score | 0.46 to 1.11 (wheat 0.46) |
| Energy, kcal per 100 g DM | 400.5 to 428.9 (wheat 400.9) |
| Fat, g per 100 g DM | 6.22 to 11.65 (wheat 2.05) |

**What the front shows.**

- **Wheat is at exactly 60% in all 255 blends.** Every objective prefers less
  wheat, so the gluten constraint always binds. The 60% floor is the most
  important number in the model, and Stage 6 must test it.
- **Only nine flours ever appear**, and only five often: wheat, soya bean,
  fermented locust bean, egusi melon seed, black cowpea. Taro, sweet apple, shea
  fruit and the *Citrullus* melon seed appear at the low-phytate end.
- **Neither dissertation ingredient is on the front.** No Pareto-optimal blend
  holds 1% or more pearl millet or African star apple. On these three objectives
  other flours beat them: soya and cowpea on protein quality and fibre, locust
  bean on phytate. This is not a verdict on your biscuits, which were made for
  other reasons (sensory, local availability), but it is a result to own.
- **The trade-off steepens at the low-phytate end** (figure, panel a). Along the
  protein-best blends, tightening the index from 1.0 to 0.63 lowers quality-adjusted
  protein from 19.85 to 16.47 g (a sixth); below 0.4 it falls fast, to 11.18 g at
  0.42 and 3.27 g at 0.26. This is because the low-phytate flours (locust bean, shea)
  carry no scored protein in this model.
- **As the phytate cap tightens, locust bean replaces soya** (figure, panel b).

## 4. Which blends stay optimal across weights

**Method.** Scale each objective over the front from 0 (worst) to 1 (best), with
the phytate index reversed so that higher is better. For every weight vector
(w_protein, w_fibre, w_mineral) on a 0.05 grid summing to 1 (231 vectors), pick
the front blend with the highest weighted sum. Count how often each blend, and
each **family** (the set of non-wheat flours a blend holds at 1% or more), wins.

| Family | Share of the 231 weight vectors | Distinct blends |
| --- | --- | --- |
| Locust bean + soya + cowpea | 51.1% | 6 |
| Locust bean + soya | 21.2% | 8 |
| Locust bean + soya + sweet apple | 8.2% | 2 |
| Locust bean + shea fruit | 5.6% | 1 |
| Soya + cowpea + egusi | 4.8% | 3 |
| Locust bean + soya + egusi | 4.8% | 9 |
| four others | 4.3% | 5 |

Over all weights:

- a blend containing **soya bean** wins 93.9% of the weight vectors;
- one containing **fermented locust bean** wins 92.2%;
- one containing **both** wins 86.1%;
- one containing **cowpea** wins 59.7%.

The robust result is not one exact blend. It is the core: **60% wheat, soya bean
near its cap, and fermented locust bean**, with cowpea added when fibre and
protein matter more and locust bean pushed up when minerals matter more.

## 5. Four blends to report

Each was chosen by a rule fixed in `named_blends`, not by eye.

| | Rule | Composition (% of dry matter) | Weight vectors won |
| --- | --- | --- | --- |
| A | wins the most weight vectors | wheat 60.0, soya 25.0, cowpea 11.7, locust bean 3.3 | 36.4% |
| B | wins at equal weights (1/3 each) | wheat 60.0, soya 25.0, locust bean 13.6, cowpea 1.4 | 8.7% |
| C | most quality-adjusted protein | wheat 60.0, soya 25.0, egusi 10.0, cowpea 5.0 | 2.6% |
| D | lowest phytate index | wheat 60.0, locust bean 25.0, shea fruit 15.0 | 5.6% |

**Change against 100% white wheat flour** (per 100 g dry matter):

| | Wheat | A | B | C | D |
| --- | --- | --- | --- | --- | --- |
| Protein, g | 11.85 | 19.77 (+66.9%) | 21.36 (+80.3%) | 19.85 (+67.6%) | 17.68 (+49.3%) |
| Amino acid score | 0.46 | 1.11 (+140.8%) | 1.06 (+131.0%) | 1.02 (+121.0%) | 0.46 (0.0%) |
| Quality-adjusted protein, g | 5.45 | 18.48 (+239.3%) | 16.07 (+195.1%) | 19.85 (+264.5%) | 3.27 (-40.0%) |
| Fibre, g | 3.19 | 11.74 (+268.2%) | 11.03 (+245.7%) | 10.21 (+220.0%) | 8.28 (+159.6%) |
| Iron, mg | 2.28 | 4.89 (+114.5%) | 6.04 (+165.2%) | 4.52 (+98.5%) | 6.50 (+185.5%) |
| Zinc, mg | 0.57 | 2.35 (+312.6%) | 2.47 (+333.1%) | 2.35 (+313.0%) | 1.90 (+233.2%) |
| Phytate:iron | 5.20 | 5.20 (0.0%) | 3.34 (-35.9%) | 5.08 (-2.4%) | 1.34 (-74.3%) |
| Phytate:zinc | 24.37 | 12.67 (-48.0%) | 9.56 (-60.8%) | 11.43 (-53.1%) | 5.36 (-78.0%) |
| Energy, kcal | 400.9 | 400.5 (-0.1%) | 410.4 (+2.4%) | 424.1 (+5.8%) | 406.7 (+1.4%) |
| Fat, g | 2.05 | 6.74 (+228.6%) | 8.44 (+311.5%) | 10.81 (+427.3%) | 6.32 (+208.3%) |
| Nutrient density NDS4 | 3.17 | 7.83 (+147.0%) | 8.03 (+153.3%) | 6.95 (+119.1%) | 6.86 (+116.3%) |
| Protein without amino acid data | 0% | 6.5% | 24.8% | 0% | 59.8% |

**How to read them.**

- **A** is the blend that most weightings agree on. It roughly triples
  quality-adjusted protein (+239.3%) and fibre (+268.2%) and halves phytate:zinc
  (-48.0%), but phytate:iron sits exactly at wheat's cap (5.20). It improves
  everything except iron availability, which it holds level.
- **B** is the balanced choice: almost as good on protein and fibre, and the only
  one of the first three that clearly improves iron availability (-35.9%).
  A quarter of its protein comes from locust bean, which has no amino acid data,
  so its true protein quality is probably higher than shown.
- **C** is the protein-first blend; it adds 10% egusi and has the most fat.
- **D** is the mineral-first corner. Its quality-adjusted protein is *below*
  wheat's, but that is an artefact: 59.8% of its protein comes from locust bean
  and shea fruit, which the model counts as zero quality. Treat D as the edge of
  what the data can say, not as a recommendation.

**Fat rises in every blend**, from 2.05 to 6.2 to 11.7 g per 100 g dry matter,
mostly from soya (18.7 g) and the seeds. For a biscuit, fat is partly the point,
but it changes dough handling. That is a laboratory question this model cannot answer.

## 6. What this model does not know

- Nothing about dough, texture, spread, colour or taste. The 60% wheat floor and
  the share caps are the only stand-ins for "can still be baked", and they are
  assumptions, not measurements.
- Fermented locust bean (soumbala) is a pungent condiment. At 13.6% of a biscuit
  flour (blend B) its flavour may be unacceptable. The model cannot see that.
- Quality-adjusted protein has no digestibility correction (Stage 3).
- All composition is of raw ingredients; processing and baking losses come in Stage 5.
- Cost is not included.

## 7. Decisions that are yours

1. **Share caps.** 25% for any flour, 10% for oilseeds: my picks. Stage 6 varies them.
2. **Energy band** of +-10% of wheat flour: my pick.
3. **Locust bean.** It drives most robust blends. Keep it, cap it lower (say 5%,
   as a flavouring rather than a flour), or drop it. Each choice is one number.
4. **Which blend to carry forward.** I suggest A and B for Stage 5 and 6 as the two
   that most weightings support, with C and D as the corners.

## 8. Questions to be ready for

- *Why linear programming?* Every quantity in a blend is a weighted sum of its
  ingredients, so the problem is linear in the shares, and linear programmes are
  solved exactly and fast. Ratios like phytate:iron and the amino acid score
  become linear once multiplied out.
- *Why not a single weighted objective?* The weights would be my opinion, and a
  weighted sum cannot find blends in a dent of the front. I trace the whole front
  and then show which blends survive most weightings.
- *Why does every blend have exactly 60% wheat?* Swapping wheat for the flours the
  optimiser picks (soya, cowpea, locust bean, egusi) improves every objective at
  once, so it always takes as little wheat as the gluten rule allows. That makes the 60% the single most influential
  assumption, which is why Stage 6 tests it.
- *Why are your own ingredients not on the front?* On protein quality, fibre and
  phytate, soya, cowpea and locust bean dominate them in these tables. My
  dissertation measured malted millet and processed star apple pulp, which these
  tables do not contain; Stage 5 looks at that gap.
- *How do you know the solver is right?* Every one of the 255 blends was checked
  by recomputing all constraints from its shares; a hand-made two-flour problem
  with a known optimum is in the tests; and the two corners of the weight triangle
  pick the single-objective optima, as they must.

## Figures

`reports/figures/stage4_pareto_front.png`. (a) The 255 Pareto-optimal blends:
quality-adjusted protein against phytate index, coloured by fibre, with 100% wheat
and blends A to D. (b) The composition of the protein-best blend at 40 phytate
caps from 1 down to the lowest feasible, 0.26.

`reports/figures/stage4_weight_map.png`. (a) The triangle of weights: each of the
231 weight vectors coloured by the family of blend that wins there. (b) The
composition of blends A to D.

## References

Haimes, Y.Y., Lasdon, L.S. & Wismer, D.A. 1971. On a bicriterion formulation of
the problems of integrated system identification and system optimization.
*IEEE Transactions on Systems, Man, and Cybernetics* SMC-1(3): 296-297.
https://doi.org/10.1109/tsmc.1971.4308298 (not read in full)

Mavrotas, G. 2009. Effective implementation of the epsilon-constraint method in
multi-objective mathematical programming problems. *Applied Mathematics and
Computation* 213(2): 455-465. https://doi.org/10.1016/j.amc.2009.03.037 (not read in full)
