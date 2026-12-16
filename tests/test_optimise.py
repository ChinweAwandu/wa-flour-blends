"""Stage 4: the LP on a hand-made two-flour problem, then the real front."""
import numpy as np
import pandas as pd
import pytest

from flourblend import optimise as op
from flourblend.config import PROCESSED
from flourblend.nutrition import SCORING_PATTERNS


def toy():
    """Wheat with lysine at half the pattern; a pulse with twice the lysine, twice the
    protein, more fibre and more iron and zinc for the same phytate."""
    ref = pd.Series(SCORING_PATTERNS["older_child_adult"])
    wheat = (ref * 10).to_dict() | {"LYS": 240.0, "PROTCNT": 10.0, "FIBTG": 3.0, "FE": 2.0, "ZN": 1.0}
    pulse = (ref * 20).to_dict() | {"LYS": 1920.0, "PROTCNT": 20.0, "FIBTG": 20.0, "FE": 6.0, "ZN": 3.0}
    for food in (wheat, pulse):
        food.update({"PHYTCPP": 300.0, "VITC": 0.0, "FAT": 2.0, "ENERC_KCAL": 380.0})
    c = op.coefficients(pd.DataFrame([wheat, pulse], index=[op.WHEAT, "pulse"]), [op.WHEAT, "pulse"])
    return c, op.wheat_reference(c)


def test_toy_optimum_puts_the_pulse_at_its_cap():
    c, ref = toy()
    x = op.solve(c, ref, "qap")
    assert abs(x["pulse"] - op.MAX_SHARE) < 1e-6 and abs(x[op.WHEAT] - (1 - op.MAX_SHARE)) < 1e-6
    e = op.evaluate(c, ref, x)
    # protein 0.75*10 + 0.25*20 = 12.5; lysine 660 mg -> 13.75 g pattern protein; so QAP = 12.5
    assert abs(e["qap"] - 12.5) < 1e-6 and not op.check_constraints(c, ref, x)


def test_a_cap_no_blend_can_meet_is_reported_as_infeasible():
    c, ref = toy()
    assert op.solve(c, ref, "qap", fibre_min=50.0) is None


def test_quality_adjusted_protein_is_protein_times_capped_score():
    c, ref = toy()
    for share in (0.0, 0.1, 0.25):
        e = op.evaluate(c, ref, pd.Series({op.WHEAT: 1 - share, "pulse": share}))
        assert abs(e["qap"] - e["protein"] * min(1.0, e["aas"])) < 1e-9


def test_pareto_filter_drops_dominated_and_keeps_tradeoffs():
    runs = pd.DataFrame({"x_a": [0.1, 0.2, 0.3], "qap": [10, 9, 11], "fibre": [5, 4, 3],
                         "mineral_index": [0.5, 0.6, 0.5]})
    front = op.pareto_filter(runs)
    assert sorted(front["qap"]) == [10, 11]        # (9, 4, 0.6) is beaten by (10, 5, 0.5)


def test_weight_grid_covers_the_simplex():
    grid = op.weight_grid(0.05)
    assert len(grid) == 231 and all(abs(sum(w) - 1) < 1e-12 for w in grid)


needs_data = pytest.mark.skipif(not (PROCESSED / "stage3_food_indices.csv").exists(),
                                reason="run Stages 1 to 3 first")


@pytest.fixture(scope="module")
def S():
    return op.run(grid=12, step=0.1)


@needs_data
def test_every_front_blend_meets_every_constraint(S):
    xc = [col for col in S["front"].columns if col.startswith("x_")]
    for _, row in S["front"].iterrows():
        assert not op.check_constraints(S["c"], S["ref"], row[xc].rename(lambda s: s[2:]), row["mineral_cap"])


@needs_data
def test_front_is_non_dominated(S):
    f = S["front"]
    q, b, m = f["qap"].to_numpy(), f["fibre"].to_numpy(), f["mineral_index"].to_numpy()
    for i in range(len(f)):
        dominated = (q >= q[i] - 1e-7) & (b >= b[i] - 1e-7) & (m <= m[i] + 1e-7) & \
                    ((q > q[i] + 1e-7) | (b > b[i] + 1e-7) | (m < m[i] - 1e-7))
        assert not dominated.any()


@needs_data
def test_corner_weights_pick_the_single_objective_optima(S):
    f = S["front"]
    assert f.loc[op.winner_at(f, (1, 0, 0)), "qap"] == f["qap"].max()
    assert f.loc[op.winner_at(f, (0, 0, 1)), "mineral_index"] == f["mineral_index"].min()


@needs_data
def test_every_blend_beats_wheat_on_fibre_and_is_no_worse_on_phytate(S):
    assert (S["front"]["fibre"] > S["wheat"]["fibre"]).all()
    assert (S["front"]["mineral_index"] <= 1 + 1e-6).all()
