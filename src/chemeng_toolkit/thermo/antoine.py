import json
import math
import os
import warnings

import numpy as np

from ._common import as_positive_array, match_input, range_offset

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANT_PATH = os.path.join(BASE_DIR, "data", "processed", "antoine_processed.json")

with open(ANT_PATH, "r") as f:
    ANT_DATA = json.load(f)


def _get_ranges(component):
    ranges = ANT_DATA.get(component)
    if ranges is None:
        raise ValueError(f"No Antoine data found for component '{component}'")
    return ranges


def _rank(T, r):
    """Sort key for choosing a coefficient set: smaller is better.

    Sets that contain T come first. Where several do, prefer the one with T
    furthest from its ends, because a fit is least reliable at its edges.
    """
    depth = min(T - r["Tmin"], r["Tmax"] - T)
    return range_offset(T, r["Tmin"], r["Tmax"]), -depth


def _antoine_psat(A, B, C, T):
    return 10 ** (A - B / (T + C))


def _antoine_tsat(A, B, C, P):
    return B / (A - math.log10(P)) - C


def _psat_at(component, T):
    # T + C <= 0 is past the equation's singularity, where it has no meaning.
    usable = [r for r in _get_ranges(component) if T + r["C"] > 0]
    if not usable:
        raise ValueError(f"T = {T} K is too low for the Antoine equation of '{component}'")
    r = min(usable, key=lambda r: _rank(T, r))
    return _antoine_psat(r["A"], r["B"], r["C"], T), T, r


def _tsat_at(component, P):
    candidates = [
        (_antoine_tsat(r["A"], r["B"], r["C"], P), r)
        for r in _get_ranges(component)
        if r["A"] > math.log10(P)
    ]
    if not candidates:
        raise ValueError(f"P = {P} bar is too high for the Antoine equation of '{component}'")
    T, r = min(candidates, key=lambda c: _rank(*c))
    return T, T, r


def _warn_if_extrapolated(component, results):
    outside = [(T, r) for _, T, r in results if range_offset(T, r["Tmin"], r["Tmax"]) > 0]
    if not outside:
        return
    T, r = max(outside, key=lambda item: range_offset(item[0], item[1]["Tmin"], item[1]["Tmax"]))
    offset = range_offset(T, r["Tmin"], r["Tmax"])
    warnings.warn(
        f"{component}: T = {T:.2f} K is {offset:.1f} K outside the Antoine range "
        f"({r['Tmin']}-{r['Tmax']} K). The result is extrapolated.",
        stacklevel=3,
    )


def get_antoine(component, T=None, P=None):
    """Saturation pressure at T, or saturation temperature at P.

    T is in K and P is in bar. Either can be a single number or an array.
    Returns (Psat, "bar") when T is given and (Tsat, "K") when P is given.
    Outside the fitted range the equation is extrapolated, with a warning.
    """
    if T is None and P is None:
        raise ValueError(f"Must provide either temperature T or Pressure P for component '{component}'")

    if T is not None and P is not None:
        warnings.warn("Both T and P provided. Using T to compute Psat.", stacklevel=2)

    ranges = _get_ranges(component)
    if T is not None:
        values, solve, unit = as_positive_array(T, "T"), _psat_at, ranges[0]["Punit"]
    else:
        values, solve, unit = as_positive_array(P, "P"), _tsat_at, ranges[0]["Tunit"]

    results = [solve(component, float(v)) for v in values.flat]
    _warn_if_extrapolated(component, results)
    answer = np.array([value for value, _, _ in results]).reshape(values.shape)
    return match_input(answer), unit
