import json
import os
import numpy as np

#File pathway

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CP_PATH = os.path.join(BASE_DIR, "data", "processed", "cp_processed.json")

with open(CP_PATH, "r") as f:
    CP_DATA = json.load(f)

# function to evaluate the Cp even out of temp ranges

def _range_offset(T,Tmin,Tmax):
    if T < Tmin:
        return Tmin, Tmin - T
    elif T > Tmax:
        return Tmax, T - Tmax
    return T, 0


def cp_table(component: str, T: float):
    comp = CP_DATA.get(component)
    if comp is None or "table" not in comp:
        return None, None

    table = comp["table"]
    temps = np.array([row["T"] for row in table], dtype=float)
    cps = np.array([row["Cp"] for row in table], dtype=float)

    Tmin = temps.min()
    Tmax = temps.max()

    Teval, offset = _range_offset(T,Tmin,Tmax)

    Cp = float(np.interp(Teval, temps, cps))
    return Cp, offset

def cp_poly(component: str, T: float):
    comp = CP_DATA.get(component)
    if comp is None or "poly" not in comp:
        return None, None

    coeffs = comp["poly"]["coeffs"]
    a3, a2, a1, a0 = coeffs

    if "table" in comp:
        temps = np.array([row["T"] for row in comp["table"]], dtype=float)
        Tmin = temps.min()
        Tmax = temps.max()
        _, offset = _range_offset(T,Tmin,Tmax)
    else:
        offset = 0

    Cp = float(a3*T**3 + a2*T**2 + a1*T + a0)
    return Cp, offset

def cp_shomate(component: str, T: float):
    comp = CP_DATA.get(component)
    if comp is None or "shomate" not in comp:
        return None, None

    s = comp["shomate"]
    Tmin = s["Tmin"]
    Tmax = s["Tmax"]

    Teval, offset = _range_offset(T,Tmin,Tmax)
    t = Teval/1000.0

    A = s["A"]; B = s["B"]; C = s["C"]
    D = s["D"]; E = s["E"]

    Cp = A + B*t + C*t**2 + D*t**3 + E/(t**2)
    return float(Cp), offset

def get_cp(component: str, T: float):

    cp, offset = cp_shomate(component, T)
    if cp is not None:
        if offset > 0:
            print(f"[Warning] {component}: T = {T} K is outside Shomate range. "
                  f"Using boundary value.")
        return cp

    cp, offset = cp_poly(component, T)
    if cp is not None:
        if offset > 0:
            print(f"[Warning] {component}: T = {T} K is {offset: .1f} K outside data range."
                  f"Polynomial extrapolation used.")
        return cp

    cp, offset = cp_table(component, T)
    if cp is not None:
        if offset > 0:
            print(f"[Warning] {component}: T = {T} K is {offset:.1f} K outside data range."
                  f"Using nearest endpoint")
        return cp

    raise ValueError(f"No Cp data available for '{component}' at T = {T} K.")






