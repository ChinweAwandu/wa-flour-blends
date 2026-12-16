"""The rule for reading one cell of the West African table.

WAFCT 2019 cells are one of five things (User Guide, sections 5 and 7):

    12.3      a number
    tr        trace: present, but too little to quantify
    [12.3]    a value of lower quality: doubtful data, or a different
              analytical method, definition or expression (e.g. crude fibre
              printed in the dietary fibre column)
    [tr]      a lower-quality trace
    (blank)   no data

Our rule:
    number   -> the number
    tr       -> 0.0, with is_trace = True   (the User Guide itself converts
                trace to 0 for calculation: section 6, assumptions for mixed dishes)
    [x]      -> x, with is_lower_quality = True   (kept, never dropped, so the
                analyst can decide per nutrient)
    blank    -> missing (NaN). Never 0: "no data" is not "none present".
Anything else raises an error, so nothing is coerced silently.
"""
import math
import re

_NUMBER = re.compile(r"^-?\d+(\.\d+)?$")
NAN = float("nan")


def parse_cell(raw):
    """Return (value, is_trace, is_lower_quality) for one cell."""
    if raw is None:
        return NAN, False, False
    if isinstance(raw, bool):
        raise ValueError(f"Unexpected boolean cell: {raw!r}")
    if isinstance(raw, (int, float)):
        if math.isnan(raw):
            return NAN, False, False
        return float(raw), False, False

    text = str(raw).strip()
    if text == "":
        return NAN, False, False

    lower_quality = text.startswith("[") and text.endswith("]")
    if lower_quality:
        text = text[1:-1].strip()

    if text.lower() == "tr":
        return 0.0, True, lower_quality
    if _NUMBER.match(text):
        return float(text), False, lower_quality
    raise ValueError(f"Unrecognised cell value: {raw!r}")
