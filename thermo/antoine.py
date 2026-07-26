import json
import os
import math
from ctypes.wintypes import PUINT

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANT_PATH = os.path.join(BASE_DIR,"data", "processed", "antoine_processed.json")

with open(ANT_PATH, "r") as f:
    ANT_DATA = json.load(f)

def _find_antoine_range(component, T):
    ranges = ANT_DATA.get(component)
    if ranges is None:
        raise ValueError(f"No Antoine data found for component '{component}'")

    for r in ranges:
        if r["Tmin"] <= T <= r["Tmax"]:
            return r, 0

    best = None
    best_offset = float("inf")

    for r in ranges:
        Tmin = r["Tmin"]
        Tmax = r["Tmax"]

        if T < Tmin:
            offset = Tmin - T
        else:
            offset = T - Tmax

        if offset < best_offset:
            best_offset = offset
            best = r
    return best, best_offset

def _antoine_psat(A, B, C, T):
    return 10 ** (A - B / (T + C))

def _antoine_tsat(A, B, C, P):
    return B / (A - math.log10(P)) - C

def get_antoine(component, T=None, P=None):
    if T is None and P is None:
        raise ValueError(f"Must provide either temperature T or Pressure P for component '{component}'")

    if T is not None and P is not None:
        print("[Warning] Both T and P Provided. Using T to compute Psat")
        P = None

    if P is None:
        r, offset = _find_antoine_range(component, T)
        Punit = r["Punit"]
        if offset > 0:
            print("[Warning] {Component}: T={T} K is {offset:.1f} K outside Antoine Range"
                f"({r['Tmin']}-{r['Tmax']} K). Using nearest boundary.")

        A,B,C = r["A"], r["B"], r["C"]
        P = _antoine_psat(A, B, C, T)
        return P, Punit

    ranges = ANT_DATA.get(component)
    if ranges is None:
        raise ValueError(f"No Antoine data found for component '{component}'")

    best_T = None
    best_offset = float("inf")
    best_range = None

    for r in ranges:
        A, B, C = r["A"], r["B"], r["C"]
        Tcalc = _antoine_tsat(A, B, C, P)
        Tunit = r["Tunit"]

        if Tcalc < r["Tmin"]:
            offset = r["Tmin"] - Tcalc
        elif Tcalc > r["Tmax"]:
            offset = Tcalc - r["Tmax"]
        else:
            offset = 0

        if offset < best_offset:
            best_offset = offset
            best_T = Tcalc
            best_range = r

    if best_offset > 0:
        print("[Warning] {component}: Tsat = {best_T:.2f} is {best_offset: .1f} K outside"
              f"Antoine range ({best_range['Tmin']}-{best_range['Tmax']} K). Using nearest boundary.")

    return best_T, Tunit





