"""Stage 2: exploration of the candidate flours.

Run:  python -m flourblend.explore

Reads the Stage 1 tables in data/processed and writes:
    stage2_*.csv            tables (data/processed)
    reports/figures/*.png   figures

Everything here works on a dry-matter basis, because the candidates range from
flours at 5 g water to fresh fruits at 93 g water per 100 g.
"""
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_rand_score, silhouette_score

from .config import PROCESSED, SOURCE_WAFCT

WHEAT_ID = "01_043"          # Wheat flour, white, unfortified: the base flour every blend starts from
SEED = 20261216              # fixed so every random step gives the same numbers on every run

GROUP_LABEL = {"01": "Cereals", "02": "Roots and tubers", "03": "Legumes",
               "05": "Fruits", "06": "Nuts and seeds"}

# Components that are calculated from others, so they carry no new information:
#   CHOAVLDF  = 100 - water - protein - fat - fibre - ash  (by difference)
#   ENERC_*   = a weighted sum of protein, fat, carbohydrate and fibre
#   VITA, CARTBEQ: in plant foods vitamin A (RAE) is beta-carotene equivalents / 12
#   NIA, TRP: niacin equivalents (NIAEQ) already add niacin and tryptophan / 60
#   FOLFD, FOLDFE: the same number as FOL in unfortified plant foods
DERIVED_OR_REDUNDANT = ["CHOAVLDF", "ENERC_KCAL", "ENERC_KJ", "VITA", "CARTBEQ", "NIA", "TRP",
                        "FOLFD", "FOLDFE", "WATER"]
MIN_COVERAGE = 0.95          # a nutrient must have a value for at least 95% of the foods
MAX_ZERO_SHARE = 0.50        # and be zero in at most half of them (drops cholesterol, B12, vitamin D ...)

TARGETS = ["PROTCNT", "FIBTG", "FE", "ZN"]   # the four quantities in the research question
TARGET_RATIO = 1.25          # "meaningfully more than wheat": at least 25% more per 100 g dry matter
HIGH_FAT_DM = 20.0           # g fat per 100 g dry matter above which a flour behaves as an oilseed meal
MIN_DRY_MATTER = 25.0        # g dry matter per 100 g as listed: below this, drying to a flour is impractical
PER_CATEGORY = 3             # species shortlisted per food category
DISSERTATION_SPECIES = ("Pennisetum glaucum", "Chrysophyllum albidum")   # pearl millet, African star apple


# ---------------------------------------------------------------- loading

def load_stage1():
    """The Stage 1 tables, with identifiers kept as text."""
    read = dict(keep_default_na=False, na_values=[""])
    foods = pd.read_csv(PROCESSED / "foods.csv", dtype={"food_id": str, "group_code": str}, **read)
    long = pd.read_csv(PROCESSED / "composition_long.csv", dtype={"food_id": str}, **read)
    matches = pd.read_csv(PROCESSED / "food_match_table.csv", dtype=str, keep_default_na=False)
    foods["group_code"] = foods["group_code"].str.zfill(2)
    return foods, long, matches


# ---------------------------------------------------------------- which foods, which nutrients

def analysis_foods(foods, matches):
    """The candidate foods used for exploration, and the ones set aside with the reason.

    Start from the 221 Stage 1 candidates and set aside:
      - single-variety records ("n=1"): one cultivar from one study. Fourteen pearl
        millet cultivars would otherwise count fourteen times and pull every
        statistic towards pearl millet. The species keeps its pooled record.
      - fortified variants: the same flour with added micronutrients, which would
        be a near-copy of the unfortified record.
    The records set aside come back in Stage 6 as evidence of natural variation.
    """
    candidates = foods[(foods["source"] == SOURCE_WAFCT) & foods["food_id"].isin(matches["wafct_food_id"])].copy()
    reason = pd.Series("", index=candidates.index)
    reason[candidates["single_variety_record"]] = "single-variety record"
    reason[candidates["food_name"].str.contains("fortified with")] = "fortified variant"
    candidates["set_aside"] = reason
    return candidates[reason == ""].drop(columns="set_aside"), candidates[reason != ""]


def nutrient_matrix(long, food_ids):
    """Foods x nutrients on a dry-matter basis, plus the choice of nutrients.

    Returns (X, selection, dropped_foods).
      X              complete cases only: no value is filled in or estimated
      selection      one row per component with coverage, share of zeros and the verdict
      dropped_foods  foods left out because a selected nutrient is blank, or because
                     another food has exactly the same values
    """
    rows = long[(long["source"] == SOURCE_WAFCT) & long["food_id"].isin(food_ids)]
    dm = rows.pivot(index="food_id", columns="tagname", values="value_dm")
    fresh = rows.pivot(index="food_id", columns="tagname", values="value")

    selection = pd.DataFrame({
        "coverage": dm.notna().mean().reindex(fresh.columns),
        "zero_share": (fresh == 0).sum() / fresh.notna().sum(),
    })
    selection.loc["WATER", "coverage"] = fresh["WATER"].notna().mean()
    verdict = pd.Series("used", index=selection.index)
    verdict[selection["zero_share"] > MAX_ZERO_SHARE] = "dropped: zero in more than half the foods"
    verdict[selection["coverage"] < MIN_COVERAGE] = "dropped: value missing for more than 5% of foods"
    verdict[selection.index.isin(DERIVED_OR_REDUNDANT)] = "dropped: calculated from, or the same as, another component"
    selection["verdict"] = verdict
    used = selection.index[verdict == "used"].tolist()

    X = dm[used]
    incomplete = X[X.isna().any(axis=1)]
    X = X.dropna()
    duplicate = X[X.round(6).duplicated(keep="first")]
    X = X.drop(index=duplicate.index)
    dropped = pd.concat([
        pd.DataFrame({"food_id": incomplete.index,
                      "reason": ["blank: " + ", ".join(row.index[row.isna()]) for _, row in incomplete.iterrows()]}),
        pd.DataFrame({"food_id": duplicate.index, "reason": "identical to another food on every nutrient used"}),
    ], ignore_index=True)
    return X, selection.rename_axis("tagname").reset_index(), dropped


# ---------------------------------------------------------------- transform

def log_offsets(X):
    """Half the smallest positive value of each nutrient. Added before taking logs so
    that a true zero (vitamin C in a dry grain) has a finite logarithm, without
    depending on the unit the nutrient happens to be reported in."""
    return X.where(X > 0).min() / 2.0


def standardise(X, offsets=None):
    """Optionally log-transform, then give every nutrient mean 0 and standard deviation 1.

    Why logs: nutrient contents are strongly right-skewed (a few foods hold most of
    the vitamin C). Without logs those few foods decide the principal components.
    Why standardise: otherwise potassium (hundreds of mg) outweighs zinc (a few mg)
    only because of its unit.
    """
    values = np.log(X + offsets) if offsets is not None else X
    return (values - values.mean()) / values.std(ddof=1)


# ---------------------------------------------------------------- PCA

def run_pca(Z, n_permutations=1000, seed=SEED):
    """Principal components with a permutation test for how many to interpret.

    Parallel analysis: shuffle every nutrient column independently, which destroys
    the correlations but keeps each nutrient's own distribution, and repeat. A
    component is worth interpreting only if its variance exceeds the 95th
    percentile of what shuffled data produce.
    """
    pca = PCA().fit(Z.to_numpy())
    names = [f"PC{i + 1}" for i in range(Z.shape[1])]
    scores = pd.DataFrame(pca.transform(Z.to_numpy()), index=Z.index, columns=names)
    loadings = pd.DataFrame(pca.components_.T, index=Z.columns, columns=names)

    rng = np.random.default_rng(seed)
    shuffled = np.empty((n_permutations, Z.shape[1]))
    values = Z.to_numpy()
    for i in range(n_permutations):
        permuted = np.column_stack([rng.permutation(values[:, j]) for j in range(values.shape[1])])
        shuffled[i] = PCA().fit(permuted).explained_variance_
    variance = pd.DataFrame({
        "component": names,
        "eigenvalue": pca.explained_variance_,
        "share_of_variance": pca.explained_variance_ratio_,
        "cumulative_share": np.cumsum(pca.explained_variance_ratio_),
        "shuffled_95th_percentile": np.percentile(shuffled, 95, axis=0),
    })
    variance["exceeds_shuffled"] = variance["eigenvalue"] > variance["shuffled_95th_percentile"]
    return scores, loadings, variance


# ---------------------------------------------------------------- clustering

def cut_tree(Z, k, method="ward"):
    """Hierarchical clustering cut into k groups. Ward's method joins, at each step,
    the two groups whose merger increases the within-group variance least."""
    return fcluster(linkage(Z.to_numpy(), method=method), t=k, criterion="maxclust")


def name_clusters(labels, index, order_by):
    """Rename clusters C1, C2 ... from low to high mean of `order_by` (PC1), so the
    names do not depend on the arbitrary numbers the algorithm hands out."""
    labels = pd.Series(labels, index=index)
    rank = order_by.groupby(labels).mean().sort_values().index
    return labels.map({old: f"C{i + 1}" for i, old in enumerate(rank)})


def bootstrap_stability(X, k_values, offsets, n_boot=1000, seed=SEED):
    """How well does each cluster survive resampling of the foods? (Hennig 2007)

    Draw the same number of foods with replacement, standardise and cluster them
    again, and for every original cluster record the best Jaccard overlap with any
    cluster of the resample (counted on the foods that were drawn). Averaged over
    resamples: about 0.75 or more is a stable cluster, 0.6 to 0.75 a pattern that
    should not be over-read, below 0.6 not trustworthy.
    """
    rng = np.random.default_rng(seed)
    n = len(X)
    original = {k: cut_tree(standardise(X, offsets), k) for k in k_values}
    totals = {k: np.zeros(k) for k in k_values}
    for _ in range(n_boot):
        drawn = rng.integers(0, n, n)
        tree = linkage(standardise(X.iloc[drawn], offsets).to_numpy(), method="ward")
        present = np.unique(drawn)
        for k in k_values:
            resampled = fcluster(tree, t=k, criterion="maxclust")
            groups = [set(drawn[resampled == c]) for c in range(1, k + 1)]
            for c in range(1, k + 1):
                members = set(present[original[k][present] == c])
                if not members:
                    continue
                totals[k][c - 1] += max(len(members & g) / len(members | g) for g in groups)
    rows = []
    for k in k_values:
        for c in range(1, k + 1):
            rows.append({"k": k, "cluster_number": c, "n_foods": int((original[k] == c).sum()),
                         "mean_jaccard": totals[k][c - 1] / n_boot})
    return pd.DataFrame(rows), original


def k_table(Z, stability, k_values):
    """Silhouette width and bootstrap stability for each number of clusters."""
    rows = []
    for k in k_values:
        labels = cut_tree(Z, k)
        jaccard = stability.loc[stability["k"] == k, "mean_jaccard"]
        rows.append({"k": k, "silhouette": silhouette_score(Z.to_numpy(), labels),
                     "smallest_cluster": int(np.bincount(labels)[1:].min()),
                     "min_jaccard": jaccard.min(), "mean_jaccard": jaccard.mean(),
                     "clusters_below_0.6": int((jaccard < 0.6).sum())})
    return pd.DataFrame(rows)


def choose_k(table):
    """The largest number of clusters in which every cluster is stable (mean Jaccard
    of at least 0.75). Larger k gives finer groups, but only if each one holds."""
    stable = table[table["min_jaccard"] >= 0.75]
    return int(stable["k"].max()) if len(stable) else int(table.loc[table["min_jaccard"].idxmax(), "k"])


def sensitivity(X, k, offsets, primary):
    """Does the grouping depend on our choices? Agreement of each variant with the
    primary clustering, as the adjusted Rand index (1 = identical, 0 = chance)."""
    variants = {
        "no log transform": cut_tree(standardise(X), k),
        "average linkage instead of Ward": cut_tree(standardise(X, offsets), k, method="average"),
        "complete linkage instead of Ward": cut_tree(standardise(X, offsets), k, method="complete"),
        "fibre left out (some values are crude fibre)":
            cut_tree(standardise(X.drop(columns="FIBTG"), offsets.drop("FIBTG")), k),
        "fat left out (many values are Soxhlet fat)":
            cut_tree(standardise(X.drop(columns="FAT"), offsets.drop("FAT")), k),
    }
    return pd.DataFrame([{"variant": name, "adjusted_rand_index": adjusted_rand_score(primary, labels)}
                         for name, labels in variants.items()])


# ---------------------------------------------------------------- description by food group

def group_summary(long, foods, tagnames, column):
    """Median, quartiles and range of each nutrient within each food group."""
    rows = long[(long["source"] == SOURCE_WAFCT) & long["food_id"].isin(foods["food_id"])
                & long["tagname"].isin(tagnames)]
    rows = rows.merge(foods[["food_id", "food_group"]], on="food_id")
    grouped = rows.groupby(["food_group", "tagname"])
    out = grouped[column].agg(n="count", median="median", q1=lambda s: s.quantile(0.25),
                              q3=lambda s: s.quantile(0.75), minimum="min", maximum="max")
    out["n_lower_quality"] = grouped["is_lower_quality"].sum()
    out["n_foods_in_group"] = foods.groupby("food_group").size().reindex(out.index.get_level_values(0)).to_numpy()
    return out.reset_index()


# ---------------------------------------------------------------- shortlist

def shortlist(long, foods, matches, clusters):
    """Score every candidate against wheat flour and shortlist a few species per category.

    White wheat flour is low in fibre, iron and zinc, so almost any whole food
    "beats wheat" on three of the four targets. A simple pass mark therefore
    shortlists nearly everything. The rule below ranks instead.

    Step 1, score. For each food, the ratio to white wheat flour of protein, fibre,
      iron and zinc per 100 g dry matter. The score is the geometric mean of the
      four ratios: a food has to be good across the targets, and one extreme value
      (an iron figure inflated by soil dust, say) cannot carry it.
    Step 2, one record per species: a record that reports phytate if there is one,
      then the record with the fewest lower-quality (bracketed) values among the
      four targets and phytate, then the highest score. Data quality comes before
      score, so a species is represented by its best-documented record.
    Step 3, two screens that are about feasibility, not nutrition:
      - phytate is reported, because Stage 3 cannot compute a phytate:iron ratio
        without it;
      - dry matter is at least MIN_DRY_MATTER g per 100 g as listed, so that drying
        and milling keeps at least a quarter of the weight. This removes watery
        fruits such as lemon and carambola, which no one mills.
    Step 4, the top PER_CATEGORY species of each category by score are shortlisted.
      The dissertation ingredients are added whatever their rank, because Stage 5
      needs them. Wheat itself is the base flour, so Triticum is not a candidate.
    """
    rows = long[(long["source"] == SOURCE_WAFCT) & long["food_id"].isin(foods["food_id"])]
    dm = rows.pivot(index="food_id", columns="tagname", values="value_dm")
    fresh = rows.pivot(index="food_id", columns="tagname", values="value")
    low = rows.pivot(index="food_id", columns="tagname", values="is_lower_quality")
    wheat = dm.loc[WHEAT_ID, TARGETS]

    table = foods.set_index("food_id")[["food_name", "scientific_name", "group_code", "state"]].copy()
    table["category"] = table["group_code"].map(GROUP_LABEL)
    table["dry_matter_g"] = 100.0 - fresh["WATER"]
    for tag in TARGETS:
        table[f"{tag}_dm"] = dm[tag]
        table[f"{tag}_ratio_to_wheat"] = dm[tag] / wheat[tag]
    ratios = table[[f"{t}_ratio_to_wheat" for t in TARGETS]]
    table["targets_met"] = (ratios >= TARGET_RATIO).sum(axis=1)
    table["score"] = np.exp(np.log(ratios.clip(lower=0.01)).mean(axis=1))
    table["fat_dm"] = dm["FAT"]
    table["high_fat"] = table["fat_dm"] > HIGH_FAT_DM
    table["phytate_dm"] = dm.get("PHYTCPP")
    table["phytate_reported"] = table["phytate_dm"].notna()
    # reindex to the table's own row order before reading row by row
    flagged = (low.reindex(index=table.index, columns=TARGETS + ["PHYTCPP"]).astype("boolean")
               .fillna(False).astype(bool))
    table["lower_quality_values"] = [", ".join(flagged.columns[row.to_numpy()]) for _, row in flagged.iterrows()]
    table["n_lower_quality"] = flagged.sum(axis=1)
    match = matches.set_index("wafct_food_id")
    table["amino_acid_match"] = match["match_quality"].reindex(table.index)
    table["amino_acids_reported"] = match["usda_amino_acids_reported"].reindex(table.index).astype(int)
    table["cluster"] = clusters.reindex(table.index)

    table = table[~table["scientific_name"].str.startswith("Triticum")]
    table = table.sort_values(["phytate_reported", "n_lower_quality", "score"], ascending=[False, True, False])
    species = table.groupby("scientific_name", sort=False).head(1).copy()
    species["passes_screens"] = species["phytate_reported"] & (species["dry_matter_g"] >= MIN_DRY_MATTER)
    species["rank_in_category"] = (species[species["passes_screens"]]
                                   .groupby("category")["score"].rank(ascending=False, method="first"))
    top = species["rank_in_category"] <= PER_CATEGORY
    dissertation = species["scientific_name"].str.startswith(DISSERTATION_SPECIES)
    species["shortlisted"] = top | dissertation
    species["why"] = ""
    species.loc[top, "why"] = "top " + str(PER_CATEGORY) + " of its category by score"
    species.loc[dissertation & ~top, "why"] = "dissertation ingredient, needed for Stage 5"
    species.loc[dissertation & top, "why"] += "; also a dissertation ingredient"
    return table.reset_index(), species.reset_index()


# ---------------------------------------------------------------- run everything

K_RANGE = list(range(2, 11))
K_DESCRIBED = 3              # clusters shown in the figure; k = 2 is the only fully stable split (see k_table)
# Written after reading the cluster profiles. Read them again if the data change.
CLUSTER_DESCRIPTION = {"C1": "refined\nstaples", "C2": "fruits and\ntubers", "C3": "seeds, pulses,\nwhole grains"}
DESCRIBED = ["PROTCNT", "FAT", "FIBTG", "ASH", "CA", "FE", "ZN", "MG", "P", "K", "VITC", "PHYTCPP", "ENERC_KCAL"]


def analyse(n_boot=1000):
    """Every Stage 2 result, as a dictionary of tables."""
    foods, long, matches = load_stage1()
    used, set_aside = analysis_foods(foods, matches)
    X, selection, dropped = nutrient_matrix(long, used["food_id"])
    names = foods.set_index("food_id")["food_name"]
    dropped["food_name"] = dropped["food_id"].map(names)
    category = used.set_index("food_id")["group_code"].map(GROUP_LABEL)

    offsets = log_offsets(X)
    Z = standardise(X, offsets)
    scores, loadings, variance = run_pca(Z)

    stability, numbered = bootstrap_stability(X, K_RANGE, offsets, n_boot=n_boot)
    ktable = k_table(Z, stability, K_RANGE)
    k_stable = choose_k(ktable)
    labels = {k: name_clusters(numbered[k], X.index, scores["PC1"]) for k in (k_stable, K_DESCRIBED)}
    for k, named in labels.items():                 # attach the readable names to the stability rows
        number_to_name = pd.Series(numbered[k], index=X.index).groupby(named).first()
        lookup = {number: name for name, number in number_to_name.items()}
        stability.loc[stability["k"] == k, "cluster"] = stability.loc[stability["k"] == k, "cluster_number"].map(lookup)
    sens = pd.concat([sensitivity(X, k, offsets, numbered[k]).assign(k=k) for k in (k_stable, K_DESCRIBED)],
                     ignore_index=True)

    described = labels[K_DESCRIBED]
    membership = pd.DataFrame({
        "food_name": names.reindex(X.index), "category": category.reindex(X.index),
        f"cluster_k{k_stable}": labels[k_stable], f"cluster_k{K_DESCRIBED}": described,
        "PC1": scores["PC1"], "PC2": scores["PC2"],
    }).rename_axis("food_id").reset_index()
    profile = Z.groupby(described).mean().T
    counts = pd.crosstab(category.reindex(X.index), described)

    all_records, species = shortlist(long, used, matches, described)
    summary_dm = group_summary(long, used, DESCRIBED, "value_dm")
    every_food = foods[(foods["source"] == SOURCE_WAFCT) & (foods["state"] != "recipe_calculated")]
    summary_fresh = group_summary(long, every_food, DESCRIBED, "value")

    return {"foods": foods, "long": long, "used": used, "set_aside": set_aside, "X": X, "Z": Z,
            "selection": selection, "dropped": dropped, "category": category, "scores": scores,
            "loadings": loadings, "variance": variance, "stability": stability, "k_table": ktable,
            "k_stable": k_stable, "labels": labels, "sensitivity": sens, "membership": membership,
            "profile": profile, "counts": counts, "all_records": all_records, "species": species,
            "summary_dm": summary_dm, "summary_fresh": summary_fresh}


def make_figures(result):
    """The three Stage 2 figures, as a dictionary name -> Figure."""
    from . import figures

    long, used = result["long"], result["used"]
    panels = [("PROTCNT", "g", False), ("FIBTG", "g", False), ("FE", "mg", True), ("ZN", "mg", True),
              ("PHYTCPP", "mg", True)]
    rows = long[(long["source"] == SOURCE_WAFCT) & long["food_id"].isin(used["food_id"])
                & long["tagname"].isin([p[0] for p in panels])]
    wheat = rows[rows["food_id"] == WHEAT_ID].set_index("tagname")["value_dm"]
    values = rows[rows["food_id"] != WHEAT_ID].copy()        # wheat is the reference line, not a point
    values["category"] = values["food_id"].map(result["category"])

    labelled = {WHEAT_ID: ("White wheat flour", (14, -14)), "01_017": ("Pearl millet,\nwhole grain", (16, -24)),
                "05_053": ("African\nstar apple", (12, 14)), "03_008": ("Soya bean", (-2, 30)),
                "05_004": ("Baobab pulp", (-18, 26))}
    labelled = {food: spec for food, spec in labelled.items() if food in result["scores"].index}

    k2, k3 = result["labels"][result["k_stable"]], result["labels"][K_DESCRIBED]
    stab = result["stability"].dropna(subset=["cluster"])
    lines = []
    for row in stab[stab["k"] == result["k_stable"]].itertuples():
        parts = sorted(k3[k2 == row.cluster].unique())       # which of the finer clusters it contains
        lines.append({"label": f"{result['k_stable']} groups: {' + '.join(parts)} (n = {row.n_foods})",
                      "mean_jaccard": row.mean_jaccard, "n_foods": row.n_foods})
    for row in stab[stab["k"] == K_DESCRIBED].sort_values("cluster").itertuples():
        lines.append({"label": f"{K_DESCRIBED} groups: {row.cluster} (n = {row.n_foods})",
                      "mean_jaccard": row.mean_jaccard, "n_foods": row.n_foods})

    return {
        "stage2_nutrients_by_group": figures.nutrients_by_group(values, wheat, panels),
        "stage2_pca": figures.pca_figure(result["scores"], result["loadings"], result["variance"],
                                         result["category"].reindex(result["scores"].index), labelled),
        "stage2_clusters": figures.cluster_figure(result["profile"], result["counts"], pd.DataFrame(lines),
                                                  CLUSTER_DESCRIPTION),
    }


def write_tables(result):
    """Write every Stage 2 table to data/processed."""
    out = {
        "stage2_nutrient_selection.csv": result["selection"],
        "stage2_foods_set_aside.csv": result["set_aside"][["food_id", "food_name", "set_aside"]],
        "stage2_foods_dropped_from_matrix.csv": result["dropped"],
        "stage2_group_summary_dry_matter.csv": result["summary_dm"],
        "stage2_group_summary_all_foods_fresh.csv": result["summary_fresh"],
        "stage2_pca_variance.csv": result["variance"],
        "stage2_pca_loadings.csv": result["loadings"].rename_axis("tagname").reset_index(),
        "stage2_cluster_k_table.csv": result["k_table"],
        "stage2_cluster_stability.csv": result["stability"],
        "stage2_cluster_sensitivity.csv": result["sensitivity"],
        "stage2_cluster_membership.csv": result["membership"],
        "stage2_cluster_profiles.csv": result["profile"].rename_axis("tagname").reset_index(),
        "stage2_candidate_scores.csv": result["all_records"],
        "stage2_species_shortlist.csv": result["species"],
    }
    for name, table in out.items():
        table.to_csv(PROCESSED / name, index=False)
    return list(out)


if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    from . import figures
    from .config import ROOT

    result = analyse()
    write_tables(result)
    figures.style()
    figure_dir = ROOT / "reports" / "figures"
    figure_dir.mkdir(parents=True, exist_ok=True)
    for name, figure in make_figures(result).items():
        figure.savefig(figure_dir / f"{name}.png")
    short = result["species"][result["species"]["shortlisted"]]
    print(f"foods in the matrix: {len(result['X'])}, nutrients: {result['X'].shape[1]}")
    print(f"stable number of clusters: {result['k_stable']}")
    print(short[["food_id", "food_name", "category", "score"]].to_string(index=False))
