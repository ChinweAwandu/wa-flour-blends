"""The cell-reading rule, one test per kind of cell."""
import math

import pytest

from flourblend.values import parse_cell


def test_number_is_kept():
    assert parse_cell(12.3) == (12.3, False, False)


def test_number_stored_as_text_is_read():
    assert parse_cell("1.00") == (1.0, False, False)


def test_trace_becomes_zero_and_is_flagged():
    assert parse_cell("tr") == (0.0, True, False)


def test_bracketed_value_is_kept_and_flagged_lower_quality():
    assert parse_cell("[3.1]") == (3.1, False, True)


def test_bracketed_trace_carries_both_flags():
    assert parse_cell("[tr]") == (0.0, True, True)


@pytest.mark.parametrize("blank", [None, "", "   ", float("nan")])
def test_blank_is_missing_never_zero(blank):
    value, is_trace, is_lower_quality = parse_cell(blank)
    assert math.isnan(value) and not is_trace and not is_lower_quality


def test_unknown_text_raises_instead_of_guessing():
    with pytest.raises(ValueError):
        parse_cell("n/a")
