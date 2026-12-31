"""Blend explorer: the Stage 4 model with your own constraints and priorities.

Run:  streamlit run app/streamlit_app.py
(needs the processed tables: python -m flourblend.reproduce, or Stages 1 to 3)

Everything here calls the same functions as the analysis (flourblend.optimise and
flourblend.uncertainty), so a blend shown in the app is a blend the repository's tests
cover. The numbers describe the flours, not a finished baked product: see the About tab.
"""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:          # works without `pip install -e .` too
    sys.path.insert(0, str(ROOT / "src"))

from flourblend import optimise as op            # noqa: E402
from flourblend import uncertainty as U          # noqa: E402
from flourblend.config import PROCESSED          # noqa: E402

st.set_page_config(page_title="West African flour blend explorer", layout="wide")

METRIC_LABEL = {
    "qap": "Quality-adjusted protein (g / 100 g DM)", "protein": "Protein (g / 100 g DM)",
    "aas": "Amino acid score", "fibre": "Dietary fibre (g / 100 g DM)", "iron": "Iron (mg / 100 g DM)",
    "zinc": "Zinc (mg / 100 g DM)", "phytate_fe": "Phytate : iron (molar)", "phytate_zn": "Phytate : zinc (molar)",
    "energy": "Energy (kcal / 100 g DM)",
}
AA_NAME = {"HIS": "histidine", "ILE": "isoleucine", "LEU": "leucine", "LYS": "lysine", "SAA": "methionine + cysteine",
           "AAA": "phenylalanine + tyrosine", "THR": "threonine", "TRP": "tryptophan", "VAL": "valine"}


@st.cache_resource(show_spinner="Loading the composition tables...")
def load():
    from flourblend.nutrition import SHORT_NAMES, analyse
    s3 = analyse()
    ids = [op.WHEAT] + s3["short_ids"]
    c = op.coefficients(s3["inputs"], ids)
    return c, op.wheat_reference(c), ids, SHORT_NAMES


@st.cache_data(show_spinner="Tracing the Pareto front...")
def front_for(settings_items, grid):
    c, ref, _, _ = load()
    s = U.Settings(**dict(settings_items))
    return U.trace_front(c, ref, s, grid)


def change(value, base):
    return 100 * (value / base - 1)


def blend_table(c, ref, shares, names):
    wheat = op.evaluate(c, ref, pd.Series({op.WHEAT: 1.0}))
    e = op.evaluate(c, ref, shares)
    rows = []
    for k, label in METRIC_LABEL.items():
        rows.append({"": label, "Blend": e[k], "100% wheat": wheat[k],
                     "Change (%)": change(e[k], wheat[k]) if wheat[k] else np.nan})
    table = pd.DataFrame(rows).set_index("")
    return table, e, wheat


def shares_frame(shares, names):
    s = shares[shares >= 0.0005].sort_values(ascending=False)
    return pd.DataFrame({"Flour": [names[i] for i in s.index], "Share (%)": (100 * s).round(1).to_numpy()})


def front_plot(front, chosen, names):
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    sc = ax.scatter(front["fibre"], front["qap"], c=front["mineral_index"], cmap="viridis_r", s=18,
                    edgecolor="none")
    ax.scatter(front.loc[chosen, "fibre"], front.loc[chosen, "qap"], s=140, facecolor="none",
               edgecolor="black", linewidth=1.6, label="chosen blend")
    ax.set_xlabel("Dietary fibre (g / 100 g dry matter)")
    ax.set_ylabel("Quality-adjusted protein\n(g / 100 g dry matter)")
    fig.colorbar(sc, ax=ax, label="Phytate index (1 = wheat)")
    ax.legend(loc="lower left", frameon=False)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------- page

st.title("West African composite flour blend explorer")
st.caption("Which indigenous flours can partly replace wheat to improve protein quality, fibre and "
           "iron and zinc bioavailability? Values from FAO/INFOODS WAFCT 2019 and USDA FoodData Central.")

if not (PROCESSED / "composition_long.csv").exists():
    st.error("The processed tables are missing. In a terminal, in the repository folder, run:\n\n"
             "`python -m flourblend.reproduce --quick`\n\nthen reload this page.")
    st.stop()

c, ref, ids, names = load()
candidates = [i for i in ids if i != op.WHEAT]

with st.sidebar:
    st.header("Flours")
    chosen_flours = st.multiselect("Flours the optimiser may use (wheat is always in)", candidates,
                                   default=candidates, format_func=lambda i: names[i])
    st.header("Constraints")
    wheat_min = st.slider("Wheat flour, at least (%)", 40, 95, int(100 * op.WHEAT_MIN), 5) / 100
    max_share = st.slider("Any other flour, at most (%)", 5, 60, int(100 * op.MAX_SHARE), 5) / 100
    max_fat = st.slider(f"Oilseeds (fat > {op.HIGH_FAT_DM:g} g/100 g DM), at most (%)", 0, 40,
                        int(100 * op.MAX_SHARE_HIGH_FAT), 5) / 100
    band = st.slider("Energy within ± (% of wheat)", 5, 30, int(100 * op.ENERGY_BAND), 5) / 100
    m_cap = st.slider("Phytate index, at most (1 = as wheat; lower is better)", 0.3, 2.0, 1.0, 0.05)
    st.header("Priorities")
    w_p = st.slider("Protein quality", 0, 10, 4, key="w_p")
    w_f = st.slider("Fibre", 0, 10, 3, key="w_f")
    w_m = st.slider("Low phytate (mineral bioavailability)", 0, 10, 3, key="w_m")
    grid = st.select_slider("Front detail", options=[8, 12, 20, 30], value=12, key="grid",
                            help="Grid points per objective; 30 is what the analysis used, and is slower.")

excluded = tuple((i, 0.0) for i in candidates if i not in chosen_flours)
settings = U.Settings(wheat_min=wheat_min, max_share=max_share, max_share_high_fat=max_fat, energy_band=band,
                      mineral_cap=m_cap, flour_caps=excluded)

tab_opt, tab_own, tab_about = st.tabs(["Optimise", "Check your own blend", "About and limits"])

with tab_opt:
    front = front_for(tuple(sorted((k, v) for k, v in settings.__dict__.items())), grid)
    if front is None or front.empty:
        st.warning("No blend meets all of these constraints together. Loosen one: the phytate index cap or the "
                   "share caps are the usual culprits.")
    elif w_p + w_f + w_m == 0:
        st.info("Give at least one priority a weight above zero.")
    else:
        weights = np.array([w_p, w_f, w_m], float) / (w_p + w_f + w_m)
        k = op.winner_at(front, weights) if len(front) > 1 else 0
        shares = U.shares_of(front, k)
        table, e, wheat = blend_table(c, ref, shares, names)
        left, right = st.columns([1, 1.3])
        with left:
            st.subheader("Best blend for these priorities")
            st.dataframe(shares_frame(shares, names), hide_index=True, use_container_width=True)
            st.metric("Protein quality vs wheat", f"{change(e['qap'], wheat['qap']):+.0f}%")
            st.metric("Fibre vs wheat", f"{change(e['fibre'], wheat['fibre']):+.0f}%")
            st.metric("Phytate index (1 = wheat)", f"{e['mineral_index']:.2f}")
            st.caption(f"Limiting amino acid: {AA_NAME[e['limiting']]}. {len(front)} blends on the front.")
        with right:
            st.subheader("All best trade-offs (Pareto front)")
            fig = front_plot(front, k, names)
            st.pyplot(fig, use_container_width=True)
            plt.close(fig)
        st.subheader("Blend against 100% wheat flour (per 100 g dry matter)")
        st.dataframe(table.style.format({"Blend": "{:.2f}", "100% wheat": "{:.2f}", "Change (%)": "{:+.1f}"}),
                     use_container_width=True)
        if e["mineral_index"] > 0.95 * m_cap:
            st.warning("This blend sits on (or near) the phytate cap. Stage 6 found that such a blend keeps "
                       "the cap in only about half of plausible compositions. Lower the cap a little for a margin.")

with tab_own:
    st.write("Type the share of each flour (they must add up to 100). The table is computed with the same "
             "function as the analysis; the constraint check uses the settings in the sidebar.")
    cols = st.columns(4)
    own = {}
    for n, i in enumerate(ids):
        default = 100.0 if i == op.WHEAT else 0.0
        own[i] = cols[n % 4].number_input(names[i], 0.0, 100.0, default, 1.0, key=f"own_{i}")
    total = sum(own.values())
    if abs(total - 100) > 1e-6:
        st.warning(f"The shares add up to {total:g}, not 100.")
    else:
        shares = pd.Series(own) / 100
        table, e, wheat = blend_table(c, ref, shares, names)
        st.dataframe(table.style.format({"Blend": "{:.2f}", "100% wheat": "{:.2f}", "Change (%)": "{:+.1f}"}),
                     use_container_width=True)
        broken = []
        if shares[op.WHEAT] < settings.wheat_min - 1e-9:
            broken.append(f"wheat below {100 * settings.wheat_min:g}%")
        upper = U.upper_bounds(c, settings)
        over = [names[i] for i in ids if shares[i] > upper[i] + 1e-9]
        if over:
            broken.append("above its share cap: " + ", ".join(over))
        if not (1 - band) * ref["energy"] <= e["energy"] <= (1 + band) * ref["energy"]:
            broken.append(f"energy outside ±{100 * band:g}% of wheat")
        if e["mineral_index"] > m_cap + 1e-9:
            broken.append(f"phytate index {e['mineral_index']:.2f} above the cap of {m_cap:g}")
        if broken:
            st.error("Outside the sidebar's constraints: " + "; ".join(broken) + ".")
        else:
            st.success("Within every constraint in the sidebar.")

with tab_about:
    st.markdown("""
**What the numbers are.** Composition of the flour blend per 100 g of dry matter, from the FAO/INFOODS
West African Food Composition Table 2019, with amino acids per gram of protein carried over from USDA
FoodData Central (SR Legacy). Protein quality is protein × amino acid score against the FAO (2013)
pattern for older children, adolescents and adults, capped at 1; protein from a flour with no amino acid
data (fermented locust bean) gets no credit. The phytate index is the larger of the blend's phytate:iron and
phytate:zinc molar ratios, each divided by wheat flour's own.

**What they are not.** They are not the finished biscuit or bread. Stage 5 of the repository rebuilt a
B.Sc. dissertation's five biscuits from these tables: fibre agreed in direction, but phytate and vitamin C
did not, because malting, soaking and baking change them. There is no dough rheology or sensory test here.
Table values vary by variety and processing; Stage 6 found that the exact percentages of the best blend move
with plausible composition values, while its gains over wheat hold.

**Where it comes from.** Code: MIT licence. FAO data: reuse for research and non-commercial purposes
with acknowledgement. Full method and decisions: `docs/stage1_decisions.md` to `docs/stage6_decisions.md`.
""")
