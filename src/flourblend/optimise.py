"""Stage 4: blend optimisation as a linear programme, and its Pareto front.

Run:  python -m flourblend.optimise

Decision variables: x_i, the share of flour i in the blend's dry matter.
Candidates: white wheat flour plus the 15 species shortlisted in Stage 2.

Three objectives, none of them weighted in advance:
  1. protein quality, as quality-adjusted protein (maximise)
  2. dietary fibre (maximise)
  3. mineral bioavailability, as a phytate index (minimise)

Each objective is written so that a bound on it is a linear constraint. The
Pareto front is traced with the epsilon-constraint method: bound two objectives,
optimise the third, move the bounds across a grid, keep the non-dominated
blends. Weights enter only afterwards, to ask which blends stay best when
the weights change.
"""
import itertools

import numpy as np
import pandas as pd
import pulp

from .nutrition import MOLAR_MASS, PRIMARY_PATTERN, SCORING_PATTERNS, REFERENCE_INTAKE

WHEAT = "01_043"
WHEAT_MIN = 0.60              # gluten function: at least 60% wheat flour (dry-matter basis)
MAX_SHARE = 0.25              # any other flour at most 25% of the blend
MAX_SHARE_HIGH_FAT = 0.10     # flours above HIGH_FAT_DM g fat per 100 g dry matter at most 10%
HIGH_FAT_DM = 20.0
ENERGY_BAND = 0.10            # blend energy within +-10% of wheat flour's, per 100 g dry matter
GRID = 30                     # grid points per bounded objective
TOL = 1e-7
PATTERN = pd.Series(SCORING_PATTERNS[PRIMARY_PATTERN])


# ---------------------------------------------------------------- the data the LP needs

def coefficients(inputs, ids):
    """Per 100 g dry matter of each candidate flour: everything the constraints and
    objectives multiply by x_i. Amino acids of foods without USDA data are set to
    zero and their protein is left out of the scored protein, so they add nothing to
    protein quality (the Stage 3 decision)."""
    c = inputs.loc[ids].copy()
    c["has_amino_acids"] = c[PATTERN.index].notna().all(axis=1)
    c[PATTERN.index] = c[PATTERN.index].fillna(0.0)
    c["protein_scored"] = np.where(c["has_amino_acids"], c["PROTCNT"], 0.0)
    c["phytate_mmol"] = c["PHYTCPP"] / MOLAR_MASS["PHYTCPP"]
    c["fe_mmol"] = c["FE"] / MOLAR_MASS["FE"]
    c["zn_mmol"] = c["ZN"] / MOLAR_MASS["ZN"]
    c["upper"] = np.where(c["FAT"] > HIGH_FAT_DM, MAX_SHARE_HIGH_FAT, MAX_SHARE)
    c.loc[WHEAT, "upper"] = 1.0
    if c[["PROTCNT", "FIBTG", "FE", "ZN", "PHYTCPP", "ENERC_KCAL"]].isna().any().any():
        raise ValueError("A candidate flour lacks a value the LP needs")
    return c


def wheat_reference(c):
    """Wheat flour's own phytate ratios and energy: the yardsticks of the constraints."""
    w = c.loc[WHEAT]
    return {"phytate_fe": w["phytate_mmol"] / w["fe_mmol"], "phytate_zn": w["phytate_mmol"] / w["zn_mmol"],
            "energy": w["ENERC_KCAL"]}


# ---------------------------------------------------------------- one LP

def solve(c, ref, maximise="qap", fibre_min=None, mineral_max=1.0, qap_min=None):
    """Solve one linear programme. Returns the shares (a Series) or None if infeasible.

    Constraints (all linear in x):
      sum x = 1;  x_wheat >= 0.60;  0 <= x_i <= upper_i
      energy within wheat's +-10%
      mineral index <= mineral_max, written as two constraints:
        phytate:Fe <= mineral_max * wheat's  <=>  sum x (phyt_i - m R_Fe Fe_i) <= 0
        phytate:Zn <= mineral_max * wheat's  <=>  sum x (phyt_i - m R_Zn Zn_i) <= 0
      optional floors on fibre and quality-adjusted protein
    Quality-adjusted protein (QAP) is a variable z with
        z <= sum x_i AA_ij / r_j  for every essential amino acid j
        z <= sum x_i P_i          (scored protein)
    so at the optimum z = protein x min(1, amino acid score).
    """
    ids = list(c.index)
    model = pulp.LpProblem("blend", pulp.LpMaximize)
    x = {i: pulp.LpVariable(f"x_{i}", lowBound=0, upBound=float(c.at[i, "upper"])) for i in ids}
    z = pulp.LpVariable("qap", lowBound=0)
    dot = lambda col: pulp.lpSum(float(c.at[i, col]) * x[i] for i in ids)

    model += pulp.lpSum(x.values()) == 1
    model += x[WHEAT] >= WHEAT_MIN
    model += dot("ENERC_KCAL") >= (1 - ENERGY_BAND) * ref["energy"]
    model += dot("ENERC_KCAL") <= (1 + ENERGY_BAND) * ref["energy"]
    model += pulp.lpSum((c.at[i, "phytate_mmol"] - mineral_max * ref["phytate_fe"] * c.at[i, "fe_mmol"]) * x[i]
                        for i in ids) <= 0
    model += pulp.lpSum((c.at[i, "phytate_mmol"] - mineral_max * ref["phytate_zn"] * c.at[i, "zn_mmol"]) * x[i]
                        for i in ids) <= 0
    for aa, r in PATTERN.items():
        model += z <= pulp.lpSum(float(c.at[i, aa]) / r * x[i] for i in ids)
    model += z <= dot("protein_scored")
    if fibre_min is not None:
        model += dot("FIBTG") >= fibre_min
    if qap_min is not None:
        model += z >= qap_min

    model += z if maximise == "qap" else dot("FIBTG")
    status = model.solve(pulp.PULP_CBC_CMD(msg=0))
    if pulp.LpStatus[status] != "Optimal":
        return None
    return pd.Series({i: max(0.0, x[i].value() or 0.0) for i in ids})


# ---------------------------------------------------------------- what a blend is

def evaluate(c, ref, shares):
    """Every quantity of one blend, computed directly from the shares (not from the LP)."""
    s = shares.reindex(c.index).fillna(0.0)
    mix = lambda col: float((s * c[col]).sum())
    protein, scored = mix("PROTCNT"), mix("protein_scored")
    aa = {j: mix(j) for j in PATTERN.index}
    by_aa = {j: aa[j] / r for j, r in PATTERN.items()}
    limiting = min(by_aa, key=by_aa.get)
    phyt, fe, zn = mix("phytate_mmol"), mix("fe_mmol"), mix("zn_mmol")
    energy = mix("ENERC_KCAL")
    out = {
        "protein": protein, "aas": by_aa[limiting] / scored if scored > 0 else np.nan, "limiting": limiting,
        "qap": min(scored, by_aa[limiting]), "fibre": mix("FIBTG"), "fat": mix("FAT"),
        "iron": mix("FE"), "zinc": mix("ZN"), "phytate": mix("PHYTCPP"), "energy": energy,
        "phytate_fe": phyt / fe, "phytate_zn": phyt / zn,
        "share_unscored_protein": 1 - scored / protein,
    }
    out["mineral_index"] = max(out["phytate_fe"] / ref["phytate_fe"], out["phytate_zn"] / ref["phytate_zn"])
    per_100kcal = {t: v / (energy / 100) / REFERENCE_INTAKE[t] * 100 for t, v in
                   (("PROTCNT", protein), ("FIBTG", out["fibre"]), ("FE", out["iron"]), ("ZN", out["zinc"]))}
    out["NDS4"] = float(np.mean([min(v, 100.0) for v in per_100kcal.values()]))
    return out


def check_constraints(c, ref, shares, mineral_max=1.0):
    """Every constraint, recomputed from the shares. Returns a list of what is broken."""
    s = shares.reindex(c.index).fillna(0.0)
    e = evaluate(c, ref, s)
    broken = []
    if abs(s.sum() - 1) > 1e-6: broken.append("shares do not sum to 1")
    if s[WHEAT] < WHEAT_MIN - 1e-6: broken.append("wheat below 60%")
    if (s > c["upper"] + 1e-6).any(): broken.append("a flour above its maximum share")
    if (s < -1e-9).any(): broken.append("a negative share")
    if not (1 - ENERGY_BAND) * ref["energy"] - 1e-6 <= e["energy"] <= (1 + ENERGY_BAND) * ref["energy"] + 1e-6:
        broken.append("energy outside +-10% of wheat")
    if e["mineral_index"] > mineral_max + 1e-6: broken.append("phytate ratio above the cap")
    return broken


# ---------------------------------------------------------------- the front

def minimum_mineral_index(c, ref, tol=1e-6):
    """The lowest mineral index any feasible blend can reach, by bisection on the cap
    (the cap enters the constraints linearly, so each step is one feasibility LP)."""
    lo, hi = 0.0, 1.0
    if solve(c, ref, "fibre", mineral_max=hi) is None:
        raise ValueError("No blend meets the constraints even at wheat's own phytate ratios")
    while hi - lo > tol:
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if solve(c, ref, "fibre", mineral_max=mid) is not None else (mid, hi)
    return hi


def trace_front(c, ref, grid=GRID):
    """Epsilon-constraint method.

    For every fibre floor f and mineral cap m on a grid spanning what is feasible:
      1. maximise quality-adjusted protein subject to fibre >= f and index <= m
      2. holding that protein level, maximise fibre (so a blend that ties on protein
         but has less fibre cannot get in)
    Then drop any blend dominated by another on all three objectives.
    """
    m_min = minimum_mineral_index(c, ref)
    # Payoff table: the fibre of each single-objective optimum. The fibre grid must span
    # all of them, or part of the front (here the low-phytate end) is never reached.
    payoff = [solve(c, ref, "qap"), solve(c, ref, "fibre"),
              solve(c, ref, "qap", mineral_max=m_min), solve(c, ref, "fibre", mineral_max=m_min)]
    fibres = [evaluate(c, ref, p)["fibre"] for p in payoff]
    fibre_min, fibre_max = min(fibres), max(fibres)
    rows = []
    for m_cap in np.linspace(m_min, 1.0, grid):
        for f_floor in np.linspace(fibre_min, fibre_max, grid):
            first = solve(c, ref, "qap", fibre_min=f_floor, mineral_max=m_cap)
            if first is None:
                continue
            qap = evaluate(c, ref, first)["qap"]
            second = solve(c, ref, "fibre", fibre_min=f_floor, mineral_max=m_cap, qap_min=qap - 1e-6)
            shares = second if second is not None else first
            rows.append({"mineral_cap": m_cap, "fibre_floor": f_floor, **shares.add_prefix("x_").to_dict(),
                         **evaluate(c, ref, shares)})
    runs = pd.DataFrame(rows)
    front = pareto_filter(runs)
    return runs, front, {"mineral_index_min": m_min, "fibre_max": fibre_max, "fibre_grid_min": fibre_min}


def pareto_filter(runs):
    """Keep blends that no other blend beats or equals on all three objectives with at
    least one strictly better. Exact duplicates (same shares to 4 decimals) are kept once."""
    share_cols = [col for col in runs.columns if col.startswith("x_")]
    runs = runs.loc[~runs[share_cols].round(4).duplicated()].reset_index(drop=True)
    q, f, m = runs["qap"].to_numpy(), runs["fibre"].to_numpy(), runs["mineral_index"].to_numpy()
    keep = np.ones(len(runs), bool)
    for i in range(len(runs)):
        no_worse = (q >= q[i] - TOL) & (f >= f[i] - TOL) & (m <= m[i] + TOL)
        better = (q > q[i] + TOL) | (f > f[i] + TOL) | (m < m[i] - TOL)
        keep[i] = not (no_worse & better).any()
    return runs[keep].reset_index(drop=True)


# ---------------------------------------------------------------- weights

def weight_grid(step=0.05):
    """Every weight vector (w_protein, w_fibre, w_mineral) on the simplex at this step."""
    n = round(1 / step)
    return [(a / n, b / n, (n - a - b) / n) for a in range(n + 1) for b in range(n + 1 - a)]


def normalise(front):
    """Each objective scaled to 0 (worst on the front) .. 1 (best on the front)."""
    span = lambda s: (s - s.min()) / (s.max() - s.min())
    return pd.DataFrame({"protein": span(front["qap"]), "fibre": span(front["fibre"]),
                         "mineral": span(-front["mineral_index"])})


def family(shares, names, threshold=0.01):
    """A blend's family: the non-wheat flours it holds at 1% or more, always named in
    the candidates' own order, so the same set of flours always gets the same name."""
    s = shares.drop(f"x_{WHEAT}")
    return " + ".join(names[i[2:]] for i in s.index if s[i] >= threshold) or "wheat only"


def weight_sweep(front, names, step=0.05):
    """For each weight vector, the front blend with the highest weighted sum of the
    normalised objectives. Choosing among front blends (not solving a weighted LP) is
    what lets the non-linear mineral index take part, and it can pick blends a weighted
    LP would never reach (those in dents of the front)."""
    norm = normalise(front).to_numpy()
    share_cols = [col for col in front.columns if col.startswith("x_")]
    rows = []
    for w in weight_grid(step):
        best = int(np.argmax(norm @ np.array(w)))
        rows.append({"w_protein": w[0], "w_fibre": w[1], "w_mineral": w[2], "front_index": best,
                     "family": family(front.loc[best, share_cols], names)})
    return pd.DataFrame(rows)


def winner_at(front, weights):
    """Index of the front blend with the highest weighted sum of normalised objectives."""
    return int(np.argmax(normalise(front).to_numpy() @ np.asarray(weights, float)))


def family_table(sweep):
    """Share of the weight simplex won by each family of blends."""
    out = sweep.groupby("family").agg(n_weights=("front_index", "size"), n_blends=("front_index", "nunique"))
    out["share_of_weights"] = out["n_weights"] / len(sweep)
    return out.sort_values("n_weights", ascending=False).reset_index()


def robust_blends(front, sweep, c, ref, names):
    """Blends ranked by the share of the weight simplex in which they win, with their
    composition and their change against 100% wheat flour."""
    wheat = evaluate(c, ref, pd.Series({WHEAT: 1.0}))
    share_cols = [col for col in front.columns if col.startswith("x_")]
    counts = sweep["front_index"].value_counts()
    rows = []
    for idx, n in counts.items():
        b = front.loc[idx]
        row = {"front_index": idx, "family": family(b[share_cols], names),
               "share_of_weights": n / len(sweep), "n_weights": int(n)}
        for col in share_cols:
            if b[col] >= 0.001:
                row[f"pct_{names[col[2:]]}"] = round(100 * b[col], 1)
        for k in ("qap", "aas", "protein", "fibre", "iron", "zinc", "phytate_fe", "phytate_zn",
                  "mineral_index", "energy", "fat", "NDS4"):
            row[k] = b[k]
            row[f"{k}_change_pct"] = 100 * (b[k] / wheat[k] - 1)
        rows.append(row)
    return pd.DataFrame(rows), wheat


# ---------------------------------------------------------------- run everything

def analyse(grid=GRID, step=0.05):
    from .nutrition import SHORT_NAMES, analyse as stage3

    s3 = stage3()
    ids = [WHEAT] + s3["short_ids"]
    c = coefficients(s3["inputs"], ids)
    ref = wheat_reference(c)
    runs, front, extremes = trace_front(c, ref, grid)
    sweep = weight_sweep(front, SHORT_NAMES, step)
    robust, wheat = robust_blends(front, sweep, c, ref, SHORT_NAMES)
    return {"c": c, "ref": ref, "runs": runs, "front": front, "extremes": extremes,
            "sweep": sweep, "robust": robust, "wheat": wheat, "names": SHORT_NAMES}


def along_cap(c, ref, names, n=40):
    """The protein-best blend at each phytate cap, from the loosest the front allows (1)
    down to the tightest feasible one: how the composition shifts as minerals matter more."""
    m_min = minimum_mineral_index(c, ref)
    rows = []
    for m in np.linspace(m_min, 1.0, n):
        x = solve(c, ref, "qap", mineral_max=m)
        rows.append({"mineral_cap": m, **x.add_prefix("x_").to_dict(), **evaluate(c, ref, x)})
    return pd.DataFrame(rows)


def named_blends(front, sweep, names):
    """Four blends to report, each chosen by a rule:
      A  wins the largest share of the weight simplex
      B  wins at equal weights (1/3, 1/3, 1/3)
      C  highest quality-adjusted protein
      D  lowest phytate index"""
    picks = {
        "A": int(sweep["front_index"].value_counts().idxmax()),
        "B": winner_at(front, (1 / 3, 1 / 3, 1 / 3)),
        "C": int(front["qap"].idxmax()),
        "D": int(front["mineral_index"].idxmin()),
    }
    rule = {"A": "wins most weight vectors", "B": "wins at equal weights", "C": "most quality-adjusted protein",
            "D": "lowest phytate index"}
    return picks, rule


def report_table(front, picks, rule, wheat, sweep, names):
    """The named blends with their shares and their change against 100% wheat flour."""
    xc = [col for col in front.columns if col.startswith("x_")]
    wins = sweep["front_index"].value_counts()
    rows = [{"blend": "Wheat", "rule": "100% white wheat flour", "share_of_weights": np.nan,
             "composition": "White wheat flour 100%", **{k: wheat[k] for k in METRICS}}]
    for label, idx in picks.items():
        b = front.loc[idx]
        comp = ", ".join(f"{names[col[2:]]} {100 * b[col]:.1f}%" for col in xc if b[col] >= 0.0005)
        row = {"blend": label, "rule": rule[label], "share_of_weights": wins.get(idx, 0) / len(sweep),
               "composition": comp, **{k: b[k] for k in METRICS}}
        for k in METRICS:
            if k != "limiting":
                row[f"{k}_change_pct"] = 100 * (b[k] / wheat[k] - 1) if wheat[k] else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


METRICS = ["protein", "aas", "limiting", "qap", "fibre", "iron", "zinc", "phytate", "phytate_fe", "phytate_zn",
           "mineral_index", "energy", "fat", "NDS4", "share_unscored_protein"]


def write_tables(S):
    from .config import PROCESSED
    out = {
        "stage4_epsilon_runs.csv": S["runs"],
        "stage4_pareto_front.csv": S["front"],
        "stage4_weight_sweep.csv": S["sweep"],
        "stage4_family_table.csv": S["families"],
        "stage4_named_blends.csv": S["named"],
        "stage4_along_cap.csv": S["along"],
        "stage4_settings.csv": pd.DataFrame([
            {"setting": "wheat minimum share", "value": WHEAT_MIN},
            {"setting": "maximum share of any other flour", "value": MAX_SHARE},
            {"setting": "maximum share of a flour above 20 g fat per 100 g dry matter", "value": MAX_SHARE_HIGH_FAT},
            {"setting": "energy band around wheat flour (fraction)", "value": ENERGY_BAND},
            {"setting": "wheat flour energy, kcal per 100 g dry matter", "value": S["ref"]["energy"]},
            {"setting": "phytate:iron cap (wheat flour's own)", "value": S["ref"]["phytate_fe"]},
            {"setting": "phytate:zinc cap (wheat flour's own)", "value": S["ref"]["phytate_zn"]},
            {"setting": "epsilon grid points per objective", "value": GRID},
            {"setting": "weight step", "value": 0.05},
            {"setting": "lowest feasible phytate index", "value": S["extremes"]["mineral_index_min"]},
        ]),
    }
    for name, table in out.items():
        table.to_csv(PROCESSED / name, index=False)
    return list(out)


FLOUR_STYLE = {   # colour per flour, the same in every Stage 4 figure
    "01_043": "#D9D9D9", "03_008": "#0072B2", "03_005": "#56B4E9", "03_042": "#009E73",
    "06_013": "#E69F00", "06_035": "#D55E00", "06_015": "#7F4A1F", "02_015": "#7B3294",
    "05_045": "#F0E442", "05_044": "#CC79A7", "01_017": "#B8860B", "01_184": "#8C6D1F",
    "01_039": "#A6761D", "02_019": "#9E7BB5", "02_001": "#C2A5CF", "05_053": "#1B7837",
}


def make_figures(S):
    from . import figures
    return {
        "stage4_pareto_front": figures.pareto_figure(S["front"], S["along"], S["wheat"], S["picks"], S["names"], FLOUR_STYLE),
        "stage4_weight_map": figures.weight_map(S["sweep"], S["families"], S["front"], S["picks"], S["names"], FLOUR_STYLE),
    }


def run(grid=GRID, step=0.05):
    S = analyse(grid, step)
    S["families"] = family_table(S["sweep"])
    S["picks"], rule = named_blends(S["front"], S["sweep"], S["names"])
    S["named"] = report_table(S["front"], S["picks"], rule, S["wheat"], S["sweep"], S["names"])
    S["along"] = along_cap(S["c"], S["ref"], S["names"])
    return S


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    from . import figures
    from .config import ROOT

    S = run()
    write_tables(S)
    figures.style()
    figure_dir = ROOT / "reports" / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)
    for name, fig in make_figures(S).items():
        fig.savefig(figure_dir / f"{name}.png")
    print(S["named"][["blend", "composition", "qap", "fibre", "mineral_index"]].to_string(index=False))
