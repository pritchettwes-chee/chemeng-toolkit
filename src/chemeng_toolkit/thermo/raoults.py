import numpy as np

from .antoine import get_antoine

# Runit: (R, pressure unit, volume unit). R is from the exact SI value,
# 8.31446261815324 J/(mol K), with 1 atm = 101325 Pa and 760 mmHg = 1 atm.
R_UNITS = {
    "Latm/molK": (0.08205736608096, "atm", "L"),
    "LmmHg/molK": (62.36359822153, "mmHg", "L"),
    "J/molK": (8.31446261815324, "Pa", "m3"),
    "m3Pa/molK": (8.31446261815324, "Pa", "m3"),
    "cm3atm/molK": (82.05736608096, "atm", "cm3"),
    "m3bar/molK": (8.31446261815324e-5, "bar", "m3"),
}


def get_raoults(
    component,
    T=None,
    P=None,
    x=None,
    n=None,
    V=None,
    R=None,
    Runit="J/molK"
):
    """Raoult's law or the ideal gas law, depending on the inputs.

    Raoult's law, with x the liquid mole fraction, P in bar and T in K:
        T and x give the partial pressure, (P, "bar")
        P and x give the temperature where Psat = P/x, (T, "K")

    Ideal gas law, from any three of P, V, n and T:
        Runit sets the units of P and V, both given and returned. For example
        "Latm/molK" means P in atm and V in L. n is in mol and T is in K.
        A custom R must be in the units named by Runit.
    """
    if Runit not in R_UNITS:
        raise ValueError(f"Unknown Runit '{Runit}'. Choose from: {', '.join(R_UNITS)}")
    default_R, Punit, Vunit = R_UNITS[Runit]
    if R is None:
        R = default_R

    # Lists become arrays so that the arithmetic below works on them
    T, P, x, n, V = (
        np.asarray(v, dtype=float) if np.ndim(v) else v for v in (T, P, x, n, V)
    )
    if x is not None:
        if not np.all((np.asarray(x) >= 0) & (np.asarray(x) <= 1)):
            raise ValueError(f"x must be between 0 and 1, got {x}")

    #Raoults Law: Using P = xi * Psat(T)
    if T is not None and x is not None and P is None:
        Psat, Psat_unit = get_antoine(component, T=T)
        return x * Psat, Psat_unit
    #Raoults Law: Using T = Tsat* (P/x)
    if P is not None and x is not None and T is None:
        if np.any(np.asarray(x) == 0):
            raise ValueError("x must be above zero to solve for T")
        return get_antoine(component, P=P/x)
    #Ideal Gas Law: PV = nRT
    if T is not None and n is not None and V is not None and P is None:
        return n * R * T/V, Punit
    if P is not None and V is not None and T is not None and n is None:
        return (P * V)/(R * T), "mol"
    if P is not None and n is not None and T is not None and V is None:
        return n * R * T/P, Vunit
    if P is not None and n is not None and V is not None and T is None:
        return (P * V)/(R * n), "K"

    raise ValueError("Insufficient or conflicting inputs.")
