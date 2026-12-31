"""The Streamlit app runs, and gives the analysis's own answer when asked the same question."""
from pathlib import Path

import pandas as pd
import pytest

from flourblend.config import PROCESSED

streamlit = pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402

APP = str(Path(__file__).resolve().parents[1] / "app" / "streamlit_app.py")
needs_data = pytest.mark.skipif(not (PROCESSED / "stage4_named_blends.csv").exists(),
                                reason="run python -m flourblend.reproduce first")


@needs_data
def test_app_runs_with_defaults():
    at = AppTest.from_file(APP, default_timeout=120).run()
    assert not at.exception
    assert any("Best blend" in s.value for s in at.subheader)


@needs_data
def test_equal_weights_give_stage4_blend_b():
    at = AppTest.from_file(APP, default_timeout=300).run()
    for key in ("w_p", "w_f", "w_m"):
        at.slider(key=key).set_value(5)
    at.select_slider(key="grid").set_value(30)
    at.run()
    assert not at.exception
    named = pd.read_csv(PROCESSED / "stage4_named_blends.csv").set_index("blend").loc["B"]
    metrics = {m.label: m.value for m in at.metric}
    assert metrics["Protein quality vs wheat"] == f"{named['qap_change_pct']:+.0f}%"
    assert metrics["Fibre vs wheat"] == f"{named['fibre_change_pct']:+.0f}%"
    assert metrics["Phytate index (1 = wheat)"] == f"{named['mineral_index']:.2f}"


@needs_data
def test_own_blend_tab_accepts_pure_wheat():
    at = AppTest.from_file(APP, default_timeout=120).run()
    assert any("Within every constraint" in s.value for s in at.success)
