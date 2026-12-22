"""Stage 6: the fast solver against Stage 4, the spreads, and the draws' bookkeeping."""
import numpy as np
import pandas as pd
import pytest

from flourblend import optimise as op
from flourblend import uncertainty as U
from flourblend.config import PROCESSED

needs_data = pytest.mark.skipif(not (PROCESSED / "stage4_named_blends.csv").exists(),
                                reason="run Stages 1 to 4 first")


@pytest.fixture(scope="module")
def stage():
    from flourblend.nutrition import SHORT_NAMES, analyse
    s3 = analyse()
    ids = [op.WHEAT] + s3["short_ids"]
    c = op.coefficients(s3["inputs"], ids)
    return s3, ids, c, op.wheat_reference(c), SHORT_NAMES


@needs_data
@pytest.mark.parametrize("kw", [dict(maximise="qap"), dict(maximise="fibre"),
                                dict(maximise="qap", mineral_max=0.5),
                                dict(maximise="qap", fibre_min=10.0, mineral_max=0.8)])
def test_highs_and_cbc_reach_the_same_optimum(stage, kw):
    _, _, c, ref, _ = stage
    fast = U.FastLP(c, ref, U.Settings()).solve(**kw)
    slow = op.solve(c, ref, **kw)
    e1, e2 = op.evaluate(c, ref, fast), op.evaluate(c, ref, slow)
    assert e1["qap"] == pytest.approx(e2["qap"], abs=1e-5)
    assert e1["fibre"] == pytest.approx(e2["fibre"], abs=1e-5)
    assert not op.check_constraints(c, ref, fast, kw.get("mineral_max", 1.0))


@needs_data
def test_fast_front_reproduces_the_stage4_picks(stage):
    _, ids, c, ref, names = stage
    front = U.trace_front(c, ref, U.Settings())
    a, b, share_a, _ = U.picks(front, names)
    named = pd.read_csv(PROCESSED / "stage4_named_blends.csv").set_index("blend")
    for label, idx in (("A", a), ("B", b)):
        assert front.loc[idx, "qap"] == pytest.approx(named.loc[label, "qap"], rel=1e-6)
        assert front.loc[idx, "fibre"] == pytest.approx(named.loc[label, "fibre"], rel=1e-6)
    assert share_a == pytest.approx(named.loc["A", "share_of_weights"])


@needs_data
def test_fast_evaluation_matches_optimise(stage):
    _, ids, c, ref, _ = stage
    rng = np.random.default_rng(1)
    ev = U.FastEval(c, ref)
    for _ in range(20):
        x = pd.Series(rng.dirichlet(np.ones(len(ids))), index=ids)
        fast, slow = ev(x), op.evaluate(c, ref, x)
        for k in fast:
            assert fast[k] == pytest.approx(slow[k], rel=1e-12)


def test_settings_label_names_only_what_changed():
    assert U.Settings().label() == "Stage 4 settings"
    assert U.Settings(wheat_min=0.7).label() == "wheat_min=0.7"


@needs_data
def test_caps_follow_the_settings(stage):
    _, _, c, ref, _ = stage
    up = U.upper_bounds(c, U.Settings(max_share=0.2, flour_caps=((U.LOCUST_BEAN, 0.05),)))
    assert up[op.WHEAT] == 1.0 and up[U.LOCUST_BEAN] == 0.05
    assert set(up.drop([op.WHEAT, U.LOCUST_BEAN]).unique()) <= {0.2, op.MAX_SHARE_HIGH_FAT}


@needs_data
def test_wheat_floor_binds_in_every_sensitivity_front(stage):
    """The floor is an input of the LP; the optimum must sit on it whenever it moves."""
    _, _, c, ref, names = stage
    for v in (0.55, 0.75):
        front = U.trace_front(c, ref, U.Settings(wheat_min=v), grid=8)
        assert (front[f"x_{op.WHEAT}"] - v).abs().max() < 1e-6


@needs_data
def test_a_draw_is_reproducible_and_changes_the_values(stage):
    s3, ids, c, ref, names = stage
    sd = {t: 0.2 for t in U.TAGS} | {"AMINO_ACIDS_PER_G_PROTEIN": 0.2}
    x1 = U.perturb(s3["inputs"].loc[ids], sd, np.random.default_rng([U.SEED, 3]))
    x2 = U.perturb(s3["inputs"].loc[ids], sd, np.random.default_rng([U.SEED, 3]))
    pd.testing.assert_frame_equal(x1, x2)
    assert not np.allclose(x1["PROTCNT"], s3["inputs"].loc[ids, "PROTCNT"])
    # amino acids stay positive where USDA has them, and stay missing where it has none
    aa = list(op.PATTERN.index)
    before = s3["inputs"].loc[ids, aa]
    assert (x1[aa].isna() == before.isna()).all().all()
    assert (x1[aa][before.notna()].stack().dropna() > 0).all()


@needs_data
def test_spreads_are_positive_and_wide_is_at_least_narrow(stage):
    s3 = stage[0]
    t = U.spread_table(s3["foods"], s3["long"], s3["matches"], s3["indices"]).set_index("tagname")
    assert (t["narrow"] > 0).all() and (t["wide"] >= t["narrow"] - 1e-12).all()
