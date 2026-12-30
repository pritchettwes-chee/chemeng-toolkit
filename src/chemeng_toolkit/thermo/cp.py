import json
import os
import warnings

import numpy as np

from ._common import as_positive_array, match_input, range_offset

#File pathway

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CP_PATH = os.path.join(BASE_DIR, "data", "processed", "cp_processed.json")

with open(CP_PATH, "r") as f:
    CP_DATA = json.load(f)

# Each cp_* function takes one temperature in K and returns (Cp, offset), where
# offset is how many K the temperature is outside the data (0 if inside it).
# They return (None, None) if the compound has no data of that kind.


def cp_table(component: str, T: float):
    """Linear interpolation in the table. Holds the end value outside it."""
    table = CP_DATA.get(component, {}).get("table")
    if table is None:
        return None, None

    temps = [row["T"] for row in table]
    cps = [row["Cp"] for row in table]
    return float(np.interp(T, temps, cps)), range_offset(T, temps[0], temps[-1])


def cp_poly(component: str, T: float):
    """Cubic fit to the table: smooth, but up to several percent off the table."""
    comp = CP_DATA.get(component, {})
    if "poly" not in comp:
        return None, None

    temps = [row["T"] for row in comp["table"]]
    Cp = float(np.polyval(comp["poly"]["coeffs"], T))
    return Cp, range_offset(T, temps[0], temps[-1])


def cp_shomate(component: str, T: float):
    """Shomate equation, using the range that contains T.

    Outside every range, returns the value at the nearest boundary.
    """
    ranges = CP_DATA.get(component, {}).get("shomate")
    if ranges is None:
        return None, None

    s = min(ranges, key=lambda r: range_offset(T, r["Tmin"], r["Tmax"]))
    t = min(max(T, s["Tmin"]), s["Tmax"]) / 1000.0

    Cp = s["A"] + s["B"]*t + s["C"]*t**2 + s["D"]*t**3 + s["E"]/t**2
    return Cp, range_offset(T, s["Tmin"], s["Tmax"])


def get_cp(component: str, T):
    """Ideal gas heat capacity in J/(mol K) at T in K (a number or an array).

    Uses the table where it covers T, then the Shomate equation. Outside both,
    returns the value at the nearest end of the data, with a warning.
    """
    if component not in CP_DATA:
        raise ValueError(f"No Cp data available for '{component}'")

    temps = as_positive_array(T, "T")
    values = []
    worst_T, worst_offset = None, 0.0
    for Ti in temps.flat:
        found = [method(component, float(Ti)) for method in (cp_table, cp_shomate)]
        # min keeps the first of equals, so the table wins where both apply
        cp, offset = min((f for f in found if f[0] is not None), key=lambda f: f[1])
        values.append(cp)
        if offset > worst_offset:
            worst_T, worst_offset = float(Ti), offset

    if worst_offset > 0:
        warnings.warn(
            f"{component}: T = {worst_T:.2f} K is {worst_offset:.1f} K outside the Cp data. "
            f"Using the value at the nearest end of the data.",
            stacklevel=2,
        )
    return match_input(np.array(values).reshape(temps.shape))
