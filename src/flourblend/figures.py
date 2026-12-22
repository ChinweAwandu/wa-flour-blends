"""Stage 2 figures. Plain matplotlib, so they run anywhere the package runs.

Each function takes prepared tables and returns a Figure. Nothing is computed
here except medians for the tick marks, so a figure can never disagree with
the tables written by explore.py.
"""
import matplotlib.pyplot as plt
import numpy as np

# One colour and one marker per food category, the same in every figure.
# The colours stay distinguishable in the common forms of colour blindness and
# the markers still separate the groups in a black-and-white print.
GROUP_ORDER = ["Cereals", "Roots and tubers", "Legumes", "Nuts and seeds", "Fruits"]
GROUP_COLOR = {"Cereals": "#B8860B", "Roots and tubers": "#7B3294", "Legumes": "#0072B2",
               "Nuts and seeds": "#D55E00", "Fruits": "#008060"}
GROUP_MARKER = {"Cereals": "o", "Roots and tubers": "s", "Legumes": "^", "Nuts and seeds": "D", "Fruits": "v"}

NUTRIENT_LABEL = {
    "PROTCNT": "Protein", "FAT": "Fat", "FIBTG": "Fibre", "ASH": "Ash", "CA": "Calcium", "FE": "Iron",
    "MG": "Magnesium", "P": "Phosphorus", "K": "Potassium", "NA": "Sodium", "ZN": "Zinc", "CU": "Copper",
    "THIA": "Thiamin", "RIBF": "Riboflavin", "NIAEQ": "Niacin equivalents", "VITB6C": "Vitamin B6",
    "VITC": "Vitamin C", "VITA_RAE": "Vitamin A (RAE)", "PHYTCPP": "Phytate",
}
GREY = "#6B6B6B"


def style():
    """Text sizes for a full page width (7.2 in): 9, 8 and 7 points; thin open frame; 400 dpi."""
    plt.rcParams.update({
        "font.family": ["sans-serif"], "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.6, "patch.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.major.size": 3, "xtick.major.width": 0.6, "ytick.major.size": 3, "ytick.major.width": 0.6,
        "axes.titlelocation": "left", "legend.frameon": False,
        "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def nutrients_by_group(values, wheat, panels):
    """Strip plot: one row per food category, one panel per nutrient, dry-matter basis.

    values  DataFrame with columns category, tagname, value_dm (one row per food and nutrient)
    wheat   Series tagname -> value for white wheat flour (drawn as a line, not as a point)
    panels  list of (tagname, unit, log_axis)
    """
    fig, axes = plt.subplots(1, len(panels), figsize=(7.2, 3.0), sharey=True)
    rng = np.random.default_rng(1)
    for ax, (tag, unit, log_axis) in zip(axes, panels):
        data = values[values["tagname"] == tag]
        positive = data.loc[data["value_dm"] > 0, "value_dm"]
        floor = positive.min() / 2.0                       # where zeros are drawn on a log axis
        for row, group in enumerate(GROUP_ORDER):
            x = data.loc[data["category"] == group, "value_dm"].to_numpy()
            y = row + rng.uniform(-0.22, 0.22, len(x))
            zero = x <= 0
            shown = np.where(zero, floor, x) if log_axis else x
            ax.scatter(shown[~zero], y[~zero], s=9, color=GROUP_COLOR[group], marker=GROUP_MARKER[group],
                       alpha=0.55, linewidths=0)
            if log_axis and zero.any():                    # zeros: open markers at the floor
                ax.scatter(shown[zero], y[zero], s=9, facecolors="none", edgecolors=GROUP_COLOR[group],
                           marker=GROUP_MARKER[group], linewidths=0.6)
            ax.plot([np.median(x)] * 2, [row - 0.36, row + 0.36], color="black", lw=1.6, solid_capstyle="butt")
        ax.axvline(wheat[tag], color=GREY, lw=0.9, ls=(0, (4, 2)), zorder=0)
        if log_axis:
            ax.set_xscale("log")
            ticks = [t for t in (0.1, 1, 10, 100, 1000) if positive.min() * 0.9 <= t <= positive.max() * 1.1]
            if (data["value_dm"] <= 0).any():
                ax.set_xticks([floor] + ticks)
                ax.set_xticklabels(["0"] + [f"{t:g}" for t in ticks])
            else:
                ax.set_xticks(ticks)
                ax.set_xticklabels([f"{t:g}" for t in ticks])
            ax.minorticks_off()
        ax.margins(x=0.06)
        ax.set_title(f"{NUTRIENT_LABEL[tag]}, {unit}")
    axes[0].set_yticks(range(len(GROUP_ORDER)))
    axes[0].set_yticklabels(GROUP_ORDER)
    axes[0].set_ylim(len(GROUP_ORDER) - 0.45, -0.75)
    axes[0].annotate("wheat flour", xy=(wheat[panels[0][0]], -0.62), xytext=(4, 0),
                     textcoords="offset points", fontsize=7, color=GREY, va="center")
    fig.supxlabel("per 100 g dry matter", fontsize=9, y=-0.02)
    for ax in axes[1:]:
        ax.tick_params(left=False)
    fig.subplots_adjust(wspace=0.08)
    return fig


def pca_figure(scores, loadings, variance, category, labelled):
    """(a) foods on the first two principal components; (b) what each component is made of.

    labelled  dict food_id -> (text, (dx, dy) offset of the text in points)
    """
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 4.1), gridspec_kw={"width_ratios": [1.5, 1]})
    share = variance.set_index("component")["share_of_variance"]

    for group in GROUP_ORDER:
        rows = scores[category == group]
        ax.scatter(rows["PC1"], rows["PC2"], s=16, color=GROUP_COLOR[group], marker=GROUP_MARKER[group],
                   alpha=0.75, linewidths=0, label=f"{group} ({len(rows)})")
    for food_id, (text, offset) in labelled.items():
        x, y = scores.loc[food_id, ["PC1", "PC2"]]
        ax.scatter([x], [y], s=34, facecolors="none", edgecolors="black", linewidths=0.8)
        ax.annotate(text, xy=(x, y), xytext=offset, textcoords="offset points", fontsize=8,
                    ha="left" if offset[0] >= 0 else "right", va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.5, color="black", shrinkA=0, shrinkB=3))
    # No tick marks: on a principal component only direction and share of variance matter.
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ("left", "bottom", "top", "right"):
        ax.spines[side].set_visible(False)
    ax.margins(0.08)
    ax.set_xlabel(f"PC1 ({share['PC1']:.0%} of variance) \u2192", loc="left")
    ax.set_ylabel(f"PC2 ({share['PC2']:.0%} of variance) \u2192", loc="bottom")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=3, handletextpad=0.2, columnspacing=1.0,
              borderaxespad=0.0)
    ax.set_title("Pulses and seeds separate from fruits,\ntubers and refined cereals")

    order = loadings.sort_values("PC1").index
    rows = np.arange(len(order))
    bx.axvline(0, color=GREY, lw=0.8)
    bx.hlines(rows, loadings.loc[order, "PC1"], loadings.loc[order, "PC2"], color="#C8C8C8", lw=0.8, zorder=1)
    bx.scatter(loadings.loc[order, "PC1"], rows, s=22, color="black", marker="o", label="PC1", zorder=3)
    bx.scatter(loadings.loc[order, "PC2"], rows, s=22, facecolors="white", edgecolors="black", marker="s",
               linewidths=0.9, label="PC2", zorder=3)
    bx.set_yticks(rows)
    bx.set_yticklabels([NUTRIENT_LABEL[t] for t in order])
    bx.set_xlabel("Loading")
    bx.set_xlim(-0.3, 0.52)
    bx.set_ylim(-0.7, len(order) - 0.3)
    bx.legend(loc="center left", bbox_to_anchor=(0.0, 0.47), handletextpad=0.2, borderaxespad=0.2)
    bx.set_title("PC1 follows protein and minerals,\nPC2 vitamin C and potassium")
    for letter, axis, dx in (("a", ax, -0.06), ("b", bx, -0.62)):
        axis.text(dx, 1.12, letter, transform=axis.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.subplots_adjust(wspace=0.62)
    return fig


def cluster_figure(profile, counts, stability, cluster_names):
    """(a) mean standardised nutrient content per cluster; (b) which food categories
    each cluster holds; (c) how well each cluster survives resampling.

    profile        DataFrame nutrients x clusters (mean z-score)
    counts         DataFrame categories x clusters (number of foods)
    stability      DataFrame with columns label, mean_jaccard, n_foods (one row per cluster and k)
    cluster_names  dict cluster -> short description
    """
    fig = plt.figure(figsize=(7.2, 5.4))
    grid = fig.add_gridspec(2, 2, width_ratios=[1.05, 1], height_ratios=[1, 1.05], wspace=0.75, hspace=0.62)
    ax = fig.add_subplot(grid[:, 0])
    bx = fig.add_subplot(grid[0, 1])
    cx = fig.add_subplot(grid[1, 1])
    clusters = list(profile.columns)
    headers = [f"{c}\n{cluster_names[c]}" for c in clusters]

    order = profile.sort_values(clusters[-1]).index
    image = ax.imshow(profile.loc[order].to_numpy(), cmap="RdBu_r", vmin=-1.5, vmax=1.5, aspect="auto")
    for i, tag in enumerate(order):
        for j, c in enumerate(clusters):
            value = round(float(profile.loc[tag, c]), 1) + 0.0      # + 0.0 turns -0.0 into 0.0
            ax.text(j, i, f"{value:+.1f}", ha="center", va="center", fontsize=7,
                    color="white" if abs(value) > 0.9 else "black")
    ax.set_xticks(range(len(clusters)))
    ax.set_xticklabels(headers)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, labelsize=7)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([NUTRIENT_LABEL[t] for t in order])
    ax.tick_params(axis="y", length=0)
    for side in ax.spines.values():
        side.set_visible(False)
    bar = fig.colorbar(image, ax=ax, orientation="horizontal", fraction=0.035, pad=0.03, ticks=[-1.5, 0, 1.5])
    bar.set_label("Mean standardised content\n(0 = average of all foods)", fontsize=8)
    bar.ax.tick_params(labelsize=7)
    bar.outline.set_visible(False)

    table = counts.reindex(GROUP_ORDER)[clusters]
    bx.imshow(table.to_numpy(), cmap="Greys", vmin=0, vmax=table.to_numpy().max() * 1.9, aspect="auto")
    for i in range(table.shape[0]):
        for j in range(table.shape[1]):
            bx.text(j, i, str(int(table.iat[i, j])), ha="center", va="center", fontsize=8, color="black")
    bx.set_xticks(range(len(clusters)))
    bx.set_xticklabels(clusters)
    bx.xaxis.tick_top()
    bx.set_yticks(range(len(GROUP_ORDER)))
    bx.set_yticklabels(GROUP_ORDER)
    bx.tick_params(length=0)
    for side in bx.spines.values():
        side.set_visible(False)
    bx.set_xlabel("Number of foods", fontsize=8)

    rows = np.arange(len(stability))[::-1]
    cx.axvspan(0.75, 1.0, color="#E6E6E6", zorder=0)
    cx.axvline(0.6, color=GREY, lw=0.8, ls=(0, (4, 2)))
    for y, row in zip(rows, stability.itertuples()):
        stable = row.mean_jaccard >= 0.75
        cx.plot([0, row.mean_jaccard], [y, y], color="#B0B0B0", lw=0.8, zorder=1)
        cx.scatter([row.mean_jaccard], [y], s=30, color="black" if stable else "white", edgecolors="black",
                   linewidths=0.9, zorder=3)
        cx.text(row.mean_jaccard + 0.03, y, f"{row.mean_jaccard:.2f}", va="center", fontsize=7)
    cx.set_yticks(rows)
    cx.set_yticklabels(stability["label"])
    cx.set_xlim(0, 1.08)
    cx.set_ylim(-0.6, len(stability) - 0.4)
    cx.set_xticks([0, 0.6, 0.75, 1.0])
    cx.set_xticklabels(["0", "0.6", "0.75", "1"])
    cx.set_xlabel("Bootstrap stability (mean Jaccard)")
    cx.text(0.875, len(stability) - 0.42, "stable", fontsize=7, color=GREY, ha="center", va="top")

    for letter, axis, dx, dy in (("a", ax, -0.62, 1.085), ("b", bx, -0.72, 1.2), ("c", cx, -0.72, 1.04)):
        axis.text(dx, dy, letter, transform=axis.transAxes, fontsize=10, fontweight="bold", va="bottom")
    return fig


# ---------------------------------------------------------------- Stage 3

def food_profile(table, wheat_label="White wheat flour"):
    """One row per food, four panels: amino acid score, phytate:iron and phytate:zinc
    molar ratios, and nutrient density relative to energy.

    table  DataFrame indexed by display name in drawing order, with columns category,
           aas, limiting, phytate_fe, phytate_zn, phytate_bracketed, nds_rel
    """
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 4.2), sharey=True,
                             gridspec_kw={"width_ratios": [1, 1.15, 1.15, 1]})
    rows = np.arange(len(table))
    colors = [GROUP_COLOR.get(c, "black") for c in table["category"]]
    markers = [GROUP_MARKER.get(c, "o") for c in table["category"]]

    def dots(ax, values, hollow=None):
        for y, v, col, mk, h in zip(rows, values, colors, markers,
                                    hollow if hollow is not None else [False] * len(rows)):
            if np.isnan(v):
                ax.text(0.03, y, "n.d.", transform=ax.get_yaxis_transform(), va="center", fontsize=7, color=GREY)
                continue
            ax.scatter([v], [y], s=26, marker=mk, color="white" if h else col, edgecolors=col,
                       linewidths=1.0, zorder=3)

    # amino acid score
    ax = axes[0]
    ax.axvline(1.0, color=GREY, lw=0.8, ls=(0, (4, 2)))
    dots(ax, table["aas"].to_numpy(dtype=float))
    for y, v, lim in zip(rows, table["aas"], table["limiting"]):
        if not np.isnan(v):
            ax.text(v + 0.06, y, lim, va="center", fontsize=7, color=GREY)
    ax.set_xlim(0, 1.75)
    ax.set_xticks([0, 0.5, 1, 1.5])
    ax.set_title("Amino acid score\n(older child, adult)")

    # phytate molar ratios on log axes; zeros drawn at a labelled floor
    for ax, col, limits, title in ((axes[1], "phytate_fe", (0.4, 1.0), "Phytate:iron\n(molar)"),
                                   (axes[2], "phytate_zn", (5.0, 15.0), "Phytate:zinc\n(molar)")):
        values = table[col].to_numpy(dtype=float)
        floor = 0.05 if col == "phytate_fe" else 0.5
        shown = np.where(values == 0, floor, values)
        ax.set_xscale("log")
        ax.axvspan(1e-3, limits[0], color="#E8F1E8", zorder=0)
        ax.axvspan(limits[0], limits[1], color="#F4F4E6", zorder=0)
        for x in limits:
            ax.axvline(x, color=GREY, lw=0.6)
        dots(ax, shown, hollow=table["phytate_bracketed"].to_numpy())
        top = 90 if col == "phytate_zn" else 40
        ticks = [floor, 0.4, 1, 10] if col == "phytate_fe" else [floor, 5, 15, 50]
        ax.set_xlim(floor * 0.45, top)
        ax.set_xticks(ticks)
        ax.set_xticklabels(["0"] + [f"{t:g}" for t in ticks[1:]])
        ax.minorticks_off()
        ax.set_title(title)
    axes[1].text(0.2, -0.95, "better", fontsize=7, color=GREY, ha="center")
    axes[2].text(2.0, -0.95, "better", fontsize=7, color=GREY, ha="center")

    # nutrient density relative to energy
    ax = axes[3]
    ax.axvline(1.0, color=GREY, lw=0.8, ls=(0, (4, 2)))
    dots(ax, table["nds_rel"].to_numpy(dtype=float))
    ax.set_xlim(0, 3.4)
    ax.set_xticks([0, 1, 2, 3])
    ax.set_title("Nutrient density\nper 100 kcal")

    axes[0].set_yticks(rows)
    axes[0].set_yticklabels(table.index)
    axes[0].set_ylim(len(rows) - 0.4, -1.3)
    for ax in axes[1:]:
        ax.tick_params(left=False)
    for ax in axes:
        ax.margins(y=0.02)
    fig.subplots_adjust(wspace=0.12)
    return fig


def blend_curves(lines, bases, partners, names, partner_style, cap=0.40):
    """Amino acid score against the partner's share, one panel per base flour."""
    fig, axes = plt.subplots(1, len(bases), figsize=(7.2, 2.9), sharey=True)
    for ax, base in zip(axes, bases):
        ax.axhline(1.0, color=GREY, lw=0.8, ls=(0, (4, 2)))
        if base == "01_043":
            ax.axvspan(cap * 100, 52, color="#EFEFEF", zorder=0)
            ax.text(46, 0.33, "wheat\n< 60%", fontsize=7, color=GREY, ha="center", va="bottom")
        for partner in partners:
            g = lines[(lines["base"] == base) & (lines["partner"] == partner)].dropna(subset=["aas"])
            if g.empty:
                continue
            color, marker = partner_style[partner]
            ax.plot(g["partner_share"] * 100, g["aas"], color=color, lw=1.2, marker=marker, ms=3.2,
                    markerfacecolor=color if marker in ("o", "^") else "white", markeredgewidth=0.9)
        ax.set_title(names[base])
        ax.set_xlim(-2, 52)
        ax.set_xticks([0, 20, 40])
        ax.set_ylim(0.3, 1.38)
    axes[0].set_ylabel("Amino acid score\n(lysine limiting throughout)")
    fig.supxlabel("Partner flour, % of blend dry matter", fontsize=9, y=0.0)
    handles = [plt.Line2D([], [], color=c, marker=m, ms=4, lw=1.2,
                          markerfacecolor=c if m in ("o", "^") else "white", markeredgewidth=0.9)
               for c, m in (partner_style[p] for p in partners)]
    fig.legend(handles, [names[p] for p in partners], loc="lower center", ncol=len(partners),
               bbox_to_anchor=(0.5, -0.12), handletextpad=0.3, columnspacing=1.2)
    fig.subplots_adjust(wspace=0.1)
    return fig


# ---------------------------------------------------------------- Stage 4

def pareto_figure(front, along, wheat, picks, names, style):
    """(a) the Pareto front: quality-adjusted protein against the phytate index, coloured
    by fibre; (b) the protein-best blend's composition as the phytate cap tightens."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.6), gridspec_kw={"width_ratios": [1.2, 1]})
    pts = ax.scatter(front["mineral_index"], front["qap"], c=front["fibre"], cmap="viridis", s=12,
                     linewidths=0, zorder=2)
    ax.scatter([wheat["mineral_index"]], [wheat["qap"]], s=36, marker="s", color="black", zorder=3)
    ax.annotate("100% wheat", xy=(wheat["mineral_index"], wheat["qap"]), xytext=(-8, 4),
                textcoords="offset points", ha="right", fontsize=8)
    offsets = {"A": (2, -13), "B": (8, -12), "C": (-12, 9), "D": (9, 7)}
    for label, idx in picks.items():
        b = front.loc[idx]
        ax.scatter([b["mineral_index"]], [b["qap"]], s=46, facecolors="none", edgecolors="black", linewidths=1.0, zorder=4)
        ax.annotate(label, xy=(b["mineral_index"], b["qap"]), xytext=offsets[label], textcoords="offset points",
                    fontsize=9, fontweight="bold", ha="center", va="center")
    ax.set_xlabel("Phytate index (1 = wheat flour; lower is better)")
    ax.set_ylabel("Quality-adjusted protein\n(g per 100 g dry matter)")
    ax.set_xlim(0.2, 1.06)
    ax.set_ylim(0, 22)
    bar = fig.colorbar(pts, ax=ax, fraction=0.05, pad=0.02)
    bar.set_label("Fibre, g per 100 g dry matter", fontsize=8)
    bar.ax.tick_params(labelsize=7)
    bar.outline.set_visible(False)
    ax.set_title("Protein quality falls as phytate is pushed down")

    xc = [col for col in along.columns if col.startswith("x_") and along[col].max() > 0.001]
    order = ["x_01_043"] + [col for col in xc if col != "x_01_043"]
    stack = along[order].to_numpy().T * 100
    bx.stackplot(along["mineral_cap"], stack, colors=[style[col[2:]] for col in order],
                 labels=[names[col[2:]] for col in order], linewidth=0.3, edgecolor="white")
    bx.set_xlim(along["mineral_cap"].max(), along["mineral_cap"].min())     # tighter cap to the right
    bx.set_ylim(0, 100)
    bx.set_xlabel("Phytate index cap (tighter to the right)")
    bx.set_ylabel("Share of blend dry matter, %")
    bx.legend(loc="upper center", bbox_to_anchor=(0.45, -0.24), fontsize=7, ncol=2, handlelength=1.0,
              columnspacing=0.8, borderaxespad=0)
    bx.set_title("Locust bean replaces soya\nas the cap tightens")
    for letter, axis, dx in (("a", ax, -0.3), ("b", bx, -0.3)):
        axis.text(dx, 1.08, letter, transform=axis.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.subplots_adjust(wspace=0.6)
    return fig


def weight_map(sweep, families, front, picks, names, style, top=5):
    """(a) which family of blends wins at each weight vector, on the weight triangle;
    (b) composition of blends A to D."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.2, 3.6), gridspec_kw={"width_ratios": [1.15, 1]})
    leading = list(families["family"].head(top))
    palette = ["#0072B2", "#009E73", "#E69F00", "#CC79A7", "#D55E00"]
    markers = ["o", "s", "^", "D", "v"]
    h = np.sqrt(3) / 2
    xy = lambda wp, wf, wm: (wf + wm / 2, wm * h)
    ax.plot([0, 1, 0.5, 0], [0, 0, h, 0], color=GREY, lw=0.8)
    for k, fam in enumerate(leading + ["other"]):
        rows = sweep[sweep["family"] == fam] if fam != "other" else sweep[~sweep["family"].isin(leading)]
        if rows.empty:
            continue
        px, py = xy(rows["w_protein"], rows["w_fibre"], rows["w_mineral"])
        share = len(rows) / len(sweep)
        label = f"{fam.replace('Locust bean, fermented', 'Locust bean').replace('Cowpea, black', 'Cowpea')} ({share:.0%})"
        if fam == "other":
            ax.scatter(px, py, s=16, marker="x", color=GREY, linewidths=0.8, label=label)
        else:
            ax.scatter(px, py, s=18, marker=markers[k], color=palette[k], linewidths=0, label=label)
    ax.text(-0.03, -0.05, "Protein\nquality", ha="center", va="top", fontsize=8)
    ax.text(1.03, -0.05, "Fibre", ha="center", va="top", fontsize=8)
    ax.text(0.5, h + 0.04, "Phytate index", ha="center", va="bottom", fontsize=8)
    ax.set_xlim(-0.12, 1.12)
    ax.set_ylim(-0.17, h + 0.12)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.06), fontsize=7, ncol=1, handletextpad=0.3,
              borderaxespad=0, title="Winning family (share of weights)", title_fontsize=7)
    ax.set_title("Each corner puts all weight on one objective", fontsize=9, loc="center", pad=8)

    xc = [col for col in front.columns if col.startswith("x_")]
    labels = list(picks)
    left = np.zeros(len(labels))
    used = [col for col in xc if any(front.loc[picks[l], col] > 0.0005 for l in labels)]
    order = ["x_01_043"] + [col for col in used if col != "x_01_043"]
    for col in order:
        vals = np.array([front.loc[picks[l], col] * 100 for l in labels])
        bx.barh(range(len(labels)), vals, left=left, color=style[col[2:]], edgecolor="white", linewidth=0.4,
                label=names[col[2:]], height=0.62)
        left += vals
    bx.set_yticks(range(len(labels)))
    bx.set_yticklabels(labels, fontweight="bold")
    bx.invert_yaxis()
    bx.set_xlim(0, 100)
    bx.set_xlabel("Share of blend dry matter, %")
    bx.legend(loc="upper center", bbox_to_anchor=(0.45, -0.22), fontsize=7, ncol=2, handlelength=1.0,
              columnspacing=0.8, borderaxespad=0)
    bx.set_title("Blends A to D", fontsize=9)
    for letter, axis, dx, dy in (("a", ax, -0.06, 1.1), ("b", bx, -0.12, 1.06)):
        axis.text(dx, dy, letter, transform=axis.transAxes, fontsize=10, fontweight="bold", va="bottom")
    fig.subplots_adjust(wspace=0.3)
    return fig


VALIDATION_PANELS = [
    ("Crude fibre (%)", "FIBTG", "g per 100 g biscuit", "linear",
     "Fibre rises as predicted; size fits sieved millet",
     [("primary", "whole-grain millet"), ("millet flour with bran removed (the flour was sieved)", "bran-removed millet")]),
    ("Vitamin C (mg/100g)", "VITC", "mg per 100 g biscuit", "linear",
     "Vitamin C: the tables give the control biscuit none",
     [("primary", "10% kept in baking"), ("no vitamin loss in baking", "none lost in baking")]),
    ("Phytic acid (mg/100g)", "PHYTCPP", "mg per 100 g biscuit (log scale)", "log",
     "Phytic acid: predicted to rise, measured to fall",
     [("primary", "whole-grain millet"), ("millet flour with bran removed (the flour was sieved)", "bran-removed millet"),
      ("malting removes all millet phytate", "millet phytate all removed")]),
]
SCENARIO_DASH = ["-", "--", ":"]
MEASURED_COLOR = "#B8860B"
PREDICTED_COLOR = "#0072B2"


def validation_figure(predictions, measured, comparison):
    """Stage 5: the dissertation's measured biscuits against the table-based prediction."""
    from matplotlib.ticker import FuncFormatter
    plain = FuncFormatter(lambda v, _: f"{v:g}")
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 5.6))
    order = ["A", "B", "C", "D", "E"]
    x = np.array([0, 10, 20, 30, 40])
    for ax, (analyte, tag, ylabel, scale, title, scenarios) in zip(axes.flat, VALIDATION_PANELS):
        m = measured[measured["analyte"] == analyte].set_index("sample").loc[order]
        for (label, name), dash in zip(scenarios, SCENARIO_DASH):
            ax.plot(x, predictions[label].loc[order, tag], dash, color=PREDICTED_COLOR, lw=1.3,
                    label=f"predicted, {name}")
        ax.errorbar(x, m["mean"], yerr=m["sd"], fmt="o", color=MEASURED_COLOR, ms=4.5, capsize=2, lw=0.8,
                    label="measured, mean ± SD")
        ax.set_yscale(scale)
        if scale == "log":
            ax.yaxis.set_major_formatter(plain)
            ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
        ax.set_xticks(x)
        ax.set_xlabel("Wheat flour replaced (%)")
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        if tag == "FIBTG":
            ax.set_ylim(top=4.1)   # headroom so the key sits above the data
        ax.legend(loc="upper left" if tag == "FIBTG" else "best", handlelength=2.2)
        ax.margins(x=0.06)
    ax = axes[1, 1]
    c = comparison[(comparison["scenario"] == "primary") & comparison["measured_over_predicted_A"].notna()]
    c = c.sort_values("measured_over_predicted_A")
    y = np.arange(len(c))
    ax.axvspan(0.5, 2, color="#DDDDDD", lw=0, zorder=0)
    ax.axvline(1, color=GREY, lw=0.6, zorder=1)
    ax.scatter(c["measured_over_predicted_A"], y, s=16, color=MEASURED_COLOR, zorder=3)
    names = [a.split(" (")[0].replace("Phosphorous", "Phosphorus") for a in c["analyte"]]
    ax.set_yticks(y)
    ax.set_yticklabels(names)
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(plain)
    ax.set_xlabel("Measured ÷ predicted, control biscuit (log scale)")
    ax.set_title("Control biscuit: most values far from the tables")
    ax.margins(y=0.04)
    for letter, a in zip("abcd", axes.flat):
        a.text(-0.16, 1.06, letter, transform=a.transAxes, fontweight="bold", fontsize=10, va="bottom")
    fig.tight_layout(h_pad=1.6, w_pad=1.4)
    return fig


SENSITIVITY_GROUP_LABEL = {
    "Stage 4 settings": "Stage 4", "wheat floor": "Wheat floor", "cap on any flour": "Cap, any flour",
    "cap on high-fat flours": "Cap, oilseeds", "energy band": "Energy band", "phytate cap": "Phytate cap",
    "locust bean cap": "Cap, locust bean",
}


def _setting_value(row):
    """The one number that differs from Stage 4, written for a tick label."""
    if row["group"] == "Stage 4 settings":
        return "Stage 4 settings"
    value = row["setting"].split("=")[-1].strip("(),' ")
    value = value.split(",")[-1].strip(" ()'")
    label = SENSITIVITY_GROUP_LABEL[row["group"]]
    if row["group"] in ("phytate cap",):
        return f"{label}: index ≤ {float(value):g}"
    return f"{label}: {100 * float(value):g}%"


def sensitivity_figure(sens, style=None, names=None):
    """Stage 6a: blend A under each one-at-a-time change of a constraint."""
    from .optimise import FLOUR_STYLE, WHEAT
    from .nutrition import SHORT_NAMES
    style = style or FLOUR_STYLE
    names = names or SHORT_NAMES
    s = sens[sens["feasible"]].reset_index(drop=True)
    xcols = [col for col in s.columns if col.startswith("A_x_")]
    flours = [col[4:] for col in xcols if (s[col] >= 0.005).any()]
    flours = [WHEAT] + [f for f in flours if f != WHEAT]
    y = np.arange(len(s))[::-1]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.4, 5.4), gridspec_kw={"width_ratios": [1.5, 1], "wspace": 0.12})
    left = np.zeros(len(s))
    for f in flours:
        w = 100 * s[f"A_x_{f}"].to_numpy()
        ax.barh(y, w, left=left, color=style.get(f, "#999999"), edgecolor="white", linewidth=0.4, height=0.75,
                label=names[f])
        left += w
    ax.set_yticks(y)
    ax.set_yticklabels([_setting_value(r) for _, r in s.iterrows()])
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of blend A (% of dry matter)")
    ax.set_title("Blend A: soya in all 24 settings, cowpea in 22")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=3, frameon=False, handlelength=1.2,
              columnspacing=1.0)
    bx.scatter(s["A_qap_change_pct"], y, marker="o", s=18, color="#0072B2", label="protein quality (QAP)", zorder=3)
    bx.scatter(s["A_fibre_change_pct"], y, marker="s", s=16, color="#E69F00", label="fibre", zorder=3)
    base = s.loc[s["group"] == "Stage 4 settings"].iloc[0]
    for v, colr in ((base["A_qap_change_pct"], "#0072B2"), (base["A_fibre_change_pct"], "#E69F00")):
        bx.axvline(v, color=colr, lw=0.6, ls=":", zorder=1)
    bx.set_yticks(y)
    bx.set_yticklabels([])
    bx.set_xlabel("Change against 100% wheat flour (%)")
    bx.set_title("Gains stay large")
    bx.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=1, frameon=False, handletextpad=0.3)
    for a in (ax, bx):
        a.set_ylim(-0.6, len(s) - 0.4)
    ax.text(-0.02, 1.06, "a", transform=ax.transAxes, fontweight="bold", fontsize=10, ha="right")
    bx.text(-0.02, 1.06, "b", transform=bx.transAxes, fontweight="bold", fontsize=10, ha="right")
    return fig


def monte_carlo_figure(mc, ref_picks, ids, names, style=None):
    """Stage 6b: how blend A changes when the table values are redrawn."""
    from .optimise import FLOUR_STYLE, WHEAT
    style = style or FLOUR_STYLE
    scen = ["narrow", "wide"]
    scen_label = {"narrow": "cultivar spread", "wide": "wide spread"}
    hatch = {"narrow": None, "wide": "////"}
    fig, axes = plt.subplots(1, 3, figsize=(6.55, 3.3), gridspec_kw={"width_ratios": [1.35, 1, 1], "wspace": 0.55})
    # a: how often each flour is in the re-optimised blend A
    ax = axes[0]
    ok = mc[mc["feasible"].astype(bool)]
    flours = [i for i in ids if i != WHEAT and (ok[f"A_x_{i}"] >= 0.01).mean() >= 0.02]
    freq = {sc: [(ok.loc[ok["scenario"] == sc, f"A_x_{i}"] >= 0.01).mean() * 100 for i in flours] for sc in scen}
    order = np.argsort(freq["narrow"])
    flours = [flours[k] for k in order]
    yy = np.arange(len(flours))
    for k, sc in enumerate(scen):
        vals = [freq[sc][o] for o in order]
        ax.barh(yy + (0.2 if sc == "narrow" else -0.2), vals, height=0.38,
                color=[style.get(f, "#999999") for f in flours], edgecolor="#333333", linewidth=0.4,
                hatch=hatch[sc], label=scen_label[sc])
    in_stage4 = set(i for i, v in ref_picks["A"].items() if v >= 0.01 and i != WHEAT)
    ax.set_yticks(yy)
    ax.set_yticklabels([names[f] + (" *" if f in in_stage4 else "") for f in flours])
    ax.set_xlim(0, 100)
    ax.set_xlabel("Draws with the flour in blend A (%)")
    ax.set_title("Soya stays in; the rest varies")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(facecolor="white", edgecolor="#333333", hatch=hatch[s_], label=scen_label[s_]) for s_ in scen],
              loc="lower right", frameon=False, handlelength=1.4)
    # b: how far the re-optimised blend A moves from the Stage 4 blend A
    bx = axes[1]
    for sc, ls in (("narrow", "-"), ("wide", "--")):
        d = np.sort(100 * ok.loc[ok["scenario"] == sc, "A_distance_from_stage4"].to_numpy())
        bx.step(d, np.arange(1, len(d) + 1) / len(d) * 100, where="post", color="#333333", ls=ls, lw=1.2,
                label=scen_label[sc])
    bx.axvline(5, color=GREY, lw=0.6, ls=":")
    med = {sc: 100 * ok.loc[ok["scenario"] == sc, "A_distance_from_stage4"].median() for sc in scen}
    bx.set_xlabel("Blend A that differs\nfrom Stage 4's (%)")
    bx.set_ylabel("Draws (cumulative %)")
    bx.set_title(f"Median change {med['narrow']:.0f}% / {med['wide']:.0f}%")
    bx.set_ylim(0, 102)
    bx.legend(["cultivar", "wide"], loc="lower right", bbox_to_anchor=(1.04, 0.0), frameon=False, handlelength=1.6)
    # c: the gain of the Stage 4 blend A itself, with redrawn values
    cx = axes[2]
    data, pos, cols = [], [], []
    for k, (metric, colr) in enumerate((("fixedA_qap_change_pct", "#8C8C8C"), ("fixedA_fibre_change_pct", "#C8C8C8"))):
        for j, sc in enumerate(scen):
            data.append(mc.loc[mc["scenario"] == sc, metric].to_numpy())
            pos.append(k * 2.6 + j)
            cols.append(colr)
    parts = cx.boxplot(data, positions=pos, widths=0.7, patch_artist=True, showfliers=False, whis=(5, 95),
                       medianprops={"color": "black", "lw": 1})
    for patch, colr, j in zip(parts["boxes"], cols, [0, 1, 0, 1]):
        patch.set_facecolor(colr)
        patch.set_alpha(0.85)
        patch.set_hatch(hatch[scen[j]])
    cx.axhline(0, color=GREY, lw=0.6)
    cx.set_xticks([0.5, 3.1])
    cx.set_xticklabels(["protein\nquality", "fibre"])
    cx.set_ylabel("Change against wheat flour (%)")
    cx.set_title("Stage 4 blend A: gains hold")
    for letter, a in zip("abc", axes):
        a.text(-0.02, 1.08, letter, transform=a.transAxes, fontweight="bold", fontsize=10, ha="right")
    return fig
