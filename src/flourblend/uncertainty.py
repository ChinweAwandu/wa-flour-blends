"""Stage 6: how much do the Stage 4 answers depend on the constraints and on the table values?

Run:  python -m flourblend.uncertainty            (about 15 minutes on two cores)

Two questions.

1. Sensitivity to the constraints (deterministic). Change one constraint at a time
   (wheat floor, share caps, energy band, phytate cap, locust bean cap), retrace the
   whole Pareto front exactly as in Stage 4, and see whether the most-supported blend
   and the equal-weights blend change.

2. Monte Carlo on the composition values. A table value is one number for a food whose
   real composition varies by cultivar, place and laboratory. Draw plausible values for
   every flour, retrace the front for each draw, and count how often the Stage 4 picks
   survive. Two spreads are used, so the answer is shown for a narrow and a wide view
   of the uncertainty (see spread_table()).

The LPs are the Stage 4 model, solved with HiGHS through scipy instead of CBC through
PuLP, because a Monte Carlo needs hundreds of thousands of them. test_uncertainty.py
checks that the two solvers give the same Stage 4 front picks.
"""
from dataclasses import asdict, dataclass, field, replace
import os

import numpy as np
import pandas as pd
from scipy.optimize import linprog

from . import optimise as op
from .config import PROCESSED, SOURCE_WAFCT

LOCUST_BEAN = "03_042"
TAGS = ["PROTCNT", "FIBTG", "FAT", "FE", "ZN", "PHYTCPP", "ENERC_KCAL"]
MIN_DISTINCT = 0.75          # a species' cultivar values count as measured if at least 75% of them differ
N_DRAWS = 500                # per spread scenario
MC_GRID = 20                 # epsilon grid per objective inside the Monte Carlo (checked against 30)
SAME_BLEND = 0.05            # a re-optimised blend differing from the Stage 4 blend in at most 5% of its make-up counts as the same
SEED = 20261221


# ---------------------------------------------------------------- settings

@dataclass(frozen=True)
class Settings:
    wheat_min: float = op.WHEAT_MIN
    max_share: float = op.MAX_SHARE
    max_share_high_fat: float = op.MAX_SHARE_HIGH_FAT
    high_fat_dm: float = op.HIGH_FAT_DM
    energy_band: float = op.ENERGY_BAND
    mineral_cap: float = 1.0                     # phytate index may not exceed this (1 = wheat's own ratios)
    flour_caps: tuple = field(default_factory=tuple)   # ((food_id, cap), ...) overrides

    def label(self):
        base = Settings()
        diff = {k: v for k, v in asdict(self).items() if v != asdict(base)[k]}
        return ", ".join(f"{k}={v}" for k, v in diff.items()) or "Stage 4 settings"


def upper_bounds(c, s):
    up = np.where(c["FAT"] > s.high_fat_dm, s.max_share_high_fat, s.max_share).astype(float)
    up = pd.Series(up, index=c.index)
    up[op.WHEAT] = 1.0
    for food, cap in s.flour_caps:
        if food in up.index:
            up[food] = min(up[food], cap)
    return up


# ---------------------------------------------------------------- the Stage 4 LP, with HiGHS

class FastLP:
    """The Stage 4 model in matrix form. Built once per composition and settings; each
    solve only changes the right-hand sides and the objective."""

    def __init__(self, c, ref, s, upper=None):
        self.c, self.ref, self.s = c, ref, s
        self.ids = list(c.index)
        n = len(self.ids)
        self.n = n
        aa = op.PATTERN
        rows, rhs = [], []
        e = c["ENERC_KCAL"].to_numpy(float)
        rows += [np.r_[-e, 0], np.r_[e, 0]]
        rhs += [-(1 - s.energy_band) * ref["energy"], (1 + s.energy_band) * ref["energy"]]
        self.phyt = c["phytate_mmol"].to_numpy(float)
        self.fe = c["fe_mmol"].to_numpy(float)
        self.zn = c["zn_mmol"].to_numpy(float)
        rows += [np.zeros(n + 1), np.zeros(n + 1)]            # phytate rows: filled per solve
        rhs += [0.0, 0.0]
        for j, r in aa.items():
            rows.append(np.r_[-c[j].to_numpy(float) / r, 1.0])
            rhs.append(0.0)
        rows.append(np.r_[-c["protein_scored"].to_numpy(float), 1.0])
        rhs.append(0.0)
        self.fibre = c["FIBTG"].to_numpy(float)
        rows += [np.r_[-self.fibre, 0], np.r_[np.zeros(n), -1.0]]   # fibre floor, qap floor
        rhs += [0.0, 0.0]
        self.A = np.vstack(rows)
        self.b = np.array(rhs, float)
        self.A_eq = np.r_[np.ones(n), 0.0][None, :]
        up = upper_bounds(c, s) if upper is None else upper
        self.bounds = [(s.wheat_min if i == op.WHEAT else 0.0, float(up[i])) for i in self.ids] + [(0, None)]
        self.k_phyt, self.k_fibre, self.k_qap = 2, len(rows) - 2, len(rows) - 1

    def solve(self, maximise="qap", fibre_min=None, mineral_max=1.0, qap_min=None):
        A, b = self.A.copy(), self.b.copy()
        A[self.k_phyt, :self.n] = self.phyt - mineral_max * self.ref["phytate_fe"] * self.fe
        A[self.k_phyt + 1, :self.n] = self.phyt - mineral_max * self.ref["phytate_zn"] * self.zn
        b[self.k_fibre] = -fibre_min if fibre_min is not None else 0.0
        b[self.k_qap] = -qap_min if qap_min is not None else 0.0
        cost = np.r_[np.zeros(self.n), -1.0] if maximise == "qap" else np.r_[-self.fibre, 0.0]
        res = linprog(cost, A_ub=A, b_ub=b, A_eq=self.A_eq, b_eq=[1.0], bounds=self.bounds, method="highs")
        if res.status != 0:
            return None
        return pd.Series(np.clip(res.x[:self.n], 0, None), index=self.ids)


class FastEval:
    """The few quantities the front needs (op.evaluate's qap, fibre and phytate ratios),
    with numpy instead of pandas: the Monte Carlo calls it hundreds of thousands of times.
    test_uncertainty.py checks it against op.evaluate."""

    def __init__(self, c, ref):
        self.ids = list(c.index)
        self.aa = c[list(op.PATTERN.index)].to_numpy(float) / op.PATTERN.to_numpy(float)
        self.scored = c["protein_scored"].to_numpy(float)
        self.fibre = c["FIBTG"].to_numpy(float)
        self.phyt, self.fe, self.zn = (c[k].to_numpy(float) for k in ("phytate_mmol", "fe_mmol", "zn_mmol"))
        self.ref = ref

    def __call__(self, shares):
        x = shares.reindex(self.ids).fillna(0.0).to_numpy(float)
        qap = min(float(x @ self.scored), float((x @ self.aa).min()))
        phyt = float(x @ self.phyt)
        p_fe, p_zn = phyt / float(x @ self.fe), phyt / float(x @ self.zn)
        return {"qap": qap, "fibre": float(x @ self.fibre), "phytate_fe": p_fe, "phytate_zn": p_zn,
                "mineral_index": max(p_fe / self.ref["phytate_fe"], p_zn / self.ref["phytate_zn"])}


def minimum_mineral_index(lp, tol=1e-6):
    lo, hi = 0.0, lp.s.mineral_cap
    if lp.solve("fibre", mineral_max=hi) is None:
        return None
    while hi - lo > tol:
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if lp.solve("fibre", mineral_max=mid) is not None else (mid, hi)
    return hi


def trace_front(c, ref, s, grid=op.GRID, upper=None):
    """Stage 4's epsilon-constraint front (op.trace_front) for any settings, with HiGHS.
    upper: fixed share caps per flour (the Monte Carlo keeps each flour's cap as in
    Stage 4, so a drawn fat value cannot move a flour across the high-fat line)."""
    lp = FastLP(c, ref, s, upper)
    ev = FastEval(c, ref)
    m_min = minimum_mineral_index(lp)
    if m_min is None:
        return None
    # The bisection stops at the edge of feasibility, where a second LP with another
    # objective can be judged infeasible by rounding; a relative margin of 1e-6 avoids that.
    m_lo = min(m_min * (1 + 1e-6), s.mineral_cap)
    payoff = [lp.solve("qap", mineral_max=s.mineral_cap), lp.solve("fibre", mineral_max=s.mineral_cap),
              lp.solve("qap", mineral_max=m_lo), lp.solve("fibre", mineral_max=m_lo)]
    fibres = [ev(p)["fibre"] for p in payoff if p is not None]
    if not fibres:
        return None
    rows = []
    for m_cap in np.linspace(m_lo, s.mineral_cap, grid):
        for f_floor in np.linspace(min(fibres), max(fibres), grid):
            first = lp.solve("qap", fibre_min=f_floor, mineral_max=m_cap)
            if first is None:
                continue
            qap = ev(first)["qap"]
            second = lp.solve("fibre", fibre_min=f_floor, mineral_max=m_cap, qap_min=qap - 1e-6)
            shares = second if second is not None else first
            rows.append({**shares.add_prefix("x_").to_dict(), **ev(shares)})
    return op.pareto_filter(pd.DataFrame(rows)) if rows else None


def picks(front, names, step=0.05):
    """Stage 4's two headline blends: A wins the most weight vectors, B wins at equal weights."""
    sweep = op.weight_sweep(front, names, step)
    a = int(sweep["front_index"].value_counts().idxmax())
    b = op.winner_at(front, (1 / 3, 1 / 3, 1 / 3))
    share_a = (sweep["front_index"] == a).mean()
    return a, b, share_a, sweep


def shares_of(front, idx):
    xc = [col for col in front.columns if col.startswith("x_")]
    return front.loc[idx, xc].rename(lambda k: k[2:]).astype(float)


def describe(front, idx, wheat, names):
    """One blend: its family, composition and change against 100% wheat flour."""
    x = shares_of(front, idx)
    b = front.loc[idx]
    return {
        "family": op.family(x.add_prefix("x_"), names),
        "composition": ", ".join(f"{names[i]} {100 * v:.1f}%" for i, v in x.items() if v >= 0.0005),
        "wheat_pct": 100 * x[op.WHEAT],
        "qap_change_pct": 100 * (b["qap"] / wheat["qap"] - 1),
        "fibre_change_pct": 100 * (b["fibre"] / wheat["fibre"] - 1),
        "mineral_index": b["mineral_index"],
        "phytate_fe_change_pct": 100 * (b["phytate_fe"] / wheat["phytate_fe"] - 1),
        "phytate_zn_change_pct": 100 * (b["phytate_zn"] / wheat["phytate_zn"] - 1),
    }


# ---------------------------------------------------------------- 1. constraints, one at a time

def sensitivity_settings():
    base = Settings()
    out = [("Stage 4 settings", base)]
    for v in (0.50, 0.55, 0.65, 0.70, 0.75, 0.80):
        out.append(("wheat floor", replace(base, wheat_min=v)))
    for v in (0.15, 0.20, 0.30, 0.35):
        out.append(("cap on any flour", replace(base, max_share=v)))
    for v in (0.05, 0.15, 0.20, 0.25):
        out.append(("cap on high-fat flours", replace(base, max_share_high_fat=v)))
    for v in (0.05, 0.15, 0.20):
        out.append(("energy band", replace(base, energy_band=v)))
    for v in (0.75, 1.25, 1.50):
        out.append(("phytate cap", replace(base, mineral_cap=v)))
    for v in (0.10, 0.05, 0.0):
        out.append(("locust bean cap", replace(base, flour_caps=((LOCUST_BEAN, v),))))
    return out


def constraint_sensitivity(c, ref, names, grid=op.GRID):
    wheat = op.evaluate(c, ref, pd.Series({op.WHEAT: 1.0}))
    rows, fronts = [], {}
    for group, s in sensitivity_settings():
        front = trace_front(c, ref, s, grid)
        if front is None:
            rows.append({"group": group, "setting": s.label(), "feasible": False})
            continue
        a, b, share_a, _ = picks(front, names)
        fronts[s.label()] = front
        row = {"group": group, "setting": s.label(), "feasible": True, "front_size": len(front),
               "A_share_of_weights": share_a}
        row.update({f"A_{k}": v for k, v in describe(front, a, wheat, names).items()})
        row.update({f"B_{k}": v for k, v in describe(front, b, wheat, names).items()})
        row.update({f"A_x_{i}": float(v) for i, v in shares_of(front, a).items()})
        row.update({f"B_x_{i}": float(v) for i, v in shares_of(front, b).items()})
        rows.append(row)
    return pd.DataFrame(rows), fronts


# ---------------------------------------------------------------- 2. how uncertain is a table value?

def cultivar_spread(foods, long):
    """Natural variation: WAFCT's single-variety records ("n=1"), set aside in Stage 2.

    For each species with two or more cultivar records, the SD of log(value) on a dry-
    matter basis; pooled across species (sum of squares over degrees of freedom).
    WAFCT fills gaps in a cultivar record with one shared value, which would look like
    no variation at all, so a species-nutrient group counts only if at least 75% of
    its values differ from each other.
    """
    w = foods[(foods["source"] == SOURCE_WAFCT) & foods["single_variety_record"]]
    rows = long[(long["source"] == SOURCE_WAFCT) & long["food_id"].isin(w["food_id"]) & long["tagname"].isin(TAGS)]
    raw = rows.pivot(index="food_id", columns="tagname", values="value")
    dm = rows.pivot(index="food_id", columns="tagname", values="value_dm")
    species = w.set_index("food_id")["scientific_name"]
    out = []
    for tag in TAGS:
        ss, df_, used, n = 0.0, 0, [], 0
        for sp, ids_ in species.groupby(species).groups.items():
            vals = raw.loc[raw.index.intersection(ids_), tag].dropna()
            if len(vals) >= 2 and vals.nunique() >= 2 and vals.nunique() >= MIN_DISTINCT * len(vals):
                v = np.log(dm.loc[vals.index, tag].astype(float))
                ss += float(((v - v.mean()) ** 2).sum())
                df_ += len(v) - 1
                used.append(sp)
                n += len(v)
        out.append({"tagname": tag, "sd_log": np.sqrt(ss / df_) if df_ else np.nan, "df": df_,
                    "n_records": n, "species": "; ".join(sorted(used))})
    return pd.DataFrame(out)


def cross_table_spread(long, matches):
    """Disagreement between tables: WAFCT against its grade-A USDA match (same food),
    log(WAFCT / USDA) on a dry-matter basis. Robust SD = interquartile range / 1.349, so
    a few mismatched or fortified USDA foods do not dominate."""
    a = matches[matches["match_quality"] == "A"]
    wf = long[(long["source"] == SOURCE_WAFCT) & long["tagname"].isin(TAGS)].pivot_table(
        index="food_id", columns="tagname", values="value_dm", aggfunc="first")
    us = long[(long["source"] != SOURCE_WAFCT) & long["tagname"].isin(TAGS)].pivot_table(
        index="food_id", columns="tagname", values="value_dm", aggfunc="first")
    out = []
    for tag in TAGS:
        if tag not in us.columns:
            out.append({"tagname": tag, "robust_sd_log": np.nan, "n_pairs": 0})
            continue
        x = wf[tag].reindex(a["wafct_food_id"]).to_numpy(float)
        y = us[tag].reindex(a["usda_food_id"]).to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
        lr = np.log(x[ok] / y[ok])
        q1, q3 = np.quantile(lr, [0.25, 0.75])
        out.append({"tagname": tag, "robust_sd_log": (q3 - q1) / 1.349, "n_pairs": int(ok.sum()),
                    "median_ratio": float(np.exp(np.median(lr)))})
    return pd.DataFrame(out)


def amino_acid_spread(indices):
    """Carried-over amino acids: tryptophan per g protein, WAFCT's own against USDA's
    (Stage 3's cross-check), robust SD of the log ratio."""
    lr = np.log(indices["trp_per_g_protein_wafct"] / indices["trp_per_g_protein_usda"]).dropna()
    lr = lr[np.isfinite(lr)]
    q1, q3 = np.quantile(lr, [0.25, 0.75])
    return {"robust_sd_log": (q3 - q1) / 1.349, "n_pairs": len(lr)}


def spread_table(foods, long, matches, indices):
    """The SD of log(value) per nutrient used by the Monte Carlo, in two scenarios.

    narrow: cultivar-to-cultivar variation only.
    wide:   the larger of the cultivar spread and the WAFCT-USDA disagreement. Phytate has
            no USDA counterpart, so its wide value is twice its cultivar value (my pick).
    Amino acids (per g protein) use the tryptophan cross-check in both scenarios.
    """
    cv = cultivar_spread(foods, long).set_index("tagname")
    ct = cross_table_spread(long, matches).set_index("tagname")
    aa = amino_acid_spread(indices)
    t = cv[["sd_log", "df", "n_records", "species"]].rename(columns={"sd_log": "narrow", "df": "cultivar_df",
                                                                     "n_records": "cultivar_records"})
    t["cross_table"] = ct["robust_sd_log"]
    t["cross_table_pairs"] = ct["n_pairs"]
    t["wide"] = np.fmax(t["narrow"], t["cross_table"])
    t.loc["PHYTCPP", "wide"] = 2 * t.loc["PHYTCPP", "narrow"]
    t.loc["AMINO_ACIDS_PER_G_PROTEIN"] = {"narrow": aa["robust_sd_log"], "wide": aa["robust_sd_log"],
                                          "cross_table": aa["robust_sd_log"], "cross_table_pairs": aa["n_pairs"]}
    return t.reset_index()


# ---------------------------------------------------------------- 2. the Monte Carlo

def perturb(inputs_dm, sd, rng):
    """One draw of every candidate flour's composition (per 100 g dry matter).

    Each nutrient of each flour is multiplied by its own lognormal factor with median 1,
    independently. Amino acids are drawn per gram of protein (one factor per amino acid),
    then multiplied by the drawn protein, so they move with protein as they should.
    """
    x = inputs_dm.copy()
    n = len(x)
    aa = list(op.PATTERN.index)
    per_g = x[aa].div(x["PROTCNT"], axis=0)
    for tag in TAGS:
        x[tag] = x[tag] * np.exp(rng.normal(0.0, sd[tag], n))
    per_g = per_g * np.exp(rng.normal(0.0, sd["AMINO_ACIDS_PER_G_PROTEIN"], (n, len(aa))))
    x[aa] = per_g.mul(x["PROTCNT"], axis=0)
    return x


def one_draw(args):
    k, inputs_dm, ids, sd, names, ref_picks, grid, upper = args
    rng = np.random.default_rng([SEED, k])
    x = perturb(inputs_dm, sd, rng)
    c = op.coefficients(x, ids)
    c["upper"] = upper            # caps are a design rule: they stay as in Stage 4
    ref = op.wheat_reference(c)
    wheat = op.evaluate(c, ref, pd.Series({op.WHEAT: 1.0}))
    out = {"draw": k}
    # the Stage 4 blends kept fixed: how do their gains move?
    for label, shares in ref_picks.items():
        e = op.evaluate(c, ref, shares)
        out.update({f"fixed{label}_qap_change_pct": 100 * (e["qap"] / wheat["qap"] - 1),
                    f"fixed{label}_fibre_change_pct": 100 * (e["fibre"] / wheat["fibre"] - 1),
                    f"fixed{label}_mineral_index": e["mineral_index"],
                    f"fixed{label}_feasible": not op.check_constraints(c, ref, shares)})
    # re-optimised: what would Stage 4 have picked with these values?
    front = trace_front(c, ref, Settings(), grid, upper)
    if front is None:
        out["feasible"] = False
        return out
    a, b, share_a, _ = picks(front, names)
    out.update({"feasible": True, "front_size": len(front), "A_share_of_weights": share_a})
    for label, idx in (("A", a), ("B", b)):
        d = describe(front, idx, wheat, names)
        out.update({f"{label}_{k}": v for k, v in d.items()})
        x_ = shares_of(front, idx)
        out.update({f"{label}_x_{i}": float(v) for i, v in x_.items()})
        # how much of the blend differs from the Stage 4 blend of the same label
        out[f"{label}_distance_from_stage4"] = 0.5 * float((x_ - ref_picks[label].reindex(x_.index).fillna(0)).abs().sum())
    return out


def monte_carlo(inputs_dm, ids, sd, names, ref_picks, upper, n_draws=N_DRAWS, grid=MC_GRID, processes=None):
    """Draw k uses the same random numbers in both scenarios (common random numbers), so
    the scenarios differ only in the spreads, not in luck."""
    args = [(k, inputs_dm, ids, sd, names, ref_picks, grid, upper) for k in range(n_draws)]
    processes = processes or os.cpu_count() or 1
    if processes > 1:
        from multiprocessing import get_context
        with get_context("fork").Pool(processes) as pool:
            rows = pool.map(one_draw, args, chunksize=4)
    else:
        rows = [one_draw(a) for a in args]
    return pd.DataFrame(rows)


def summarise(mc, scenario, ref_family, ids, names):
    """What the Monte Carlo says, in a few numbers per scenario."""
    ok = mc[mc["feasible"]]
    q = lambda s: f"{s.median():.1f} [{s.quantile(0.05):.1f}, {s.quantile(0.95):.1f}]"
    rows = [
        ("draws", len(mc)), ("draws with a feasible front", len(ok)),
        ("A: same family of flours as Stage 4", (ok["A_family"] == ref_family["A"]).mean()),
        ("B: same family of flours as Stage 4", (ok["B_family"] == ref_family["B"]).mean()),
        ("A: within 5% of the Stage 4 A blend", (ok["A_distance_from_stage4"] <= SAME_BLEND).mean()),
        ("B: within 5% of the Stage 4 B blend", (ok["B_distance_from_stage4"] <= SAME_BLEND).mean()),
        ("A: share of blend differing from Stage 4 A, median", ok["A_distance_from_stage4"].median()),
        ("A: wheat at its 60% floor", (ok["A_wheat_pct"] < 60.05).mean()),
        ("A: QAP change vs wheat, median [5%, 95%]", q(ok["A_qap_change_pct"])),
        ("A: fibre change vs wheat, median [5%, 95%]", q(ok["A_fibre_change_pct"])),
        ("fixed A: QAP change, median [5%, 95%]", q(mc["fixedA_qap_change_pct"])),
        ("fixed A: fibre change, median [5%, 95%]", q(mc["fixedA_fibre_change_pct"])),
        ("fixed A: still within every constraint", mc["fixedA_feasible"].mean()),
        ("fixed B: QAP change, median [5%, 95%]", q(mc["fixedB_qap_change_pct"])),
        ("fixed B: still within every constraint", mc["fixedB_feasible"].mean()),
    ]
    for i in ids:
        if i == op.WHEAT:
            continue
        rows.append((f"A contains {names[i]} (>=1%)", (ok[f"A_x_{i}"] >= 0.01).mean()))
    out = pd.DataFrame(rows, columns=["quantity", "value"])
    out.insert(0, "scenario", scenario)
    return out


# ---------------------------------------------------------------- run everything

def setup():
    """Stage 4's inputs and its two headline blends, recomputed with the fast solver."""
    from .nutrition import SHORT_NAMES, analyse as stage3

    s3 = stage3()
    ids = [op.WHEAT] + s3["short_ids"]
    c = op.coefficients(s3["inputs"], ids)
    ref = op.wheat_reference(c)
    names = SHORT_NAMES
    base = trace_front(c, ref, Settings())
    a, b, _, _ = picks(base, names)
    ref_picks = {"A": shares_of(base, a), "B": shares_of(base, b)}
    ref_family = {k: op.family(v.add_prefix("x_"), names) for k, v in ref_picks.items()}
    return {"s3": s3, "c": c, "ref": ref, "names": names, "ids": ids, "base": base,
            "ref_picks": ref_picks, "ref_family": ref_family}


def run_monte_carlo(S, n_draws=N_DRAWS, grid=MC_GRID):
    s3, c, ref, ids, names = S["s3"], S["c"], S["ref"], S["ids"], S["names"]
    spreads = spread_table(s3["foods"], s3["long"], s3["matches"], s3["indices"])
    sd_of = lambda col: spreads.set_index("tagname")[col].to_dict()
    inputs_dm = s3["inputs"].loc[ids]
    upper = upper_bounds(c, Settings())
    mc = {}
    for scenario in ("narrow", "wide"):
        mc[scenario] = monte_carlo(inputs_dm, ids, sd_of(scenario), names, S["ref_picks"], upper, n_draws,
                                   grid).assign(scenario=scenario)
    summary = pd.concat([summarise(mc[sc], sc, S["ref_family"], ids, names) for sc in mc], ignore_index=True)
    # does the coarser Monte Carlo grid pick the same blends as Stage 4's 30 x 30 grid?
    coarse = trace_front(c, ref, Settings(), grid)
    ca, cb, _, _ = picks(coarse, names)
    grid_check = pd.DataFrame([{
        "grid": grid, "A_family": op.family(shares_of(coarse, ca).add_prefix("x_"), names),
        "B_family": op.family(shares_of(coarse, cb).add_prefix("x_"), names),
        "A_distance_from_stage4": 0.5 * float((shares_of(coarse, ca) - S["ref_picks"]["A"]).abs().sum()),
        "B_distance_from_stage4": 0.5 * float((shares_of(coarse, cb) - S["ref_picks"]["B"]).abs().sum())}])
    return {"spreads": spreads, "mc": pd.concat(mc.values(), ignore_index=True), "summary": summary,
            "grid_check": grid_check}


def run(n_draws=N_DRAWS, grid=MC_GRID):
    S = setup()
    S["sensitivity"], S["fronts"] = constraint_sensitivity(S["c"], S["ref"], S["names"])
    S.update(run_monte_carlo(S, n_draws, grid))
    return S


def write_tables(R):
    if "sensitivity" in R:
        R["sensitivity"].to_csv(PROCESSED / "stage6_constraint_sensitivity.csv", index=False)
    if "mc" not in R:
        return
    R["spreads"].to_csv(PROCESSED / "stage6_composition_spread.csv", index=False)
    R["mc"].to_csv(PROCESSED / "stage6_monte_carlo_draws.csv", index=False)
    R["summary"].to_csv(PROCESSED / "stage6_monte_carlo_summary.csv", index=False)
    R["grid_check"].to_csv(PROCESSED / "stage6_grid_check.csv", index=False)


def make_figures(R):
    from . import figures
    return {"stage6_constraint_sensitivity": figures.sensitivity_figure(R["sensitivity"]),
            "stage6_monte_carlo": figures.monte_carlo_figure(R["mc"], R["ref_picks"], R["ids"], R["names"])}


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    from . import figures
    from .config import ROOT

    import argparse

    parser = argparse.ArgumentParser(description="Stage 6: constraint sensitivity and Monte Carlo")
    parser.add_argument("--draws", type=int, default=N_DRAWS, help=f"draws per spread scenario (default {N_DRAWS})")
    args = parser.parse_args()
    R = run(n_draws=args.draws)
    write_tables(R)
    figures.style()
    figure_dir = ROOT / "reports" / "figures"
    for name, fig in make_figures(R).items():
        fig.savefig(figure_dir / f"{name}.png")
    print(R["summary"].to_string(index=False))
