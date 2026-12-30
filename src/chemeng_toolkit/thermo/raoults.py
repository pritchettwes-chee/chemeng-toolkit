from .antoine import get_antoine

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
    #converting all units to J/molK - SI units
    R_units = {
        "Latm/molK": 0.082057,
        "LmmHg/molK": 62.36367,
        "J/molK": 8.3145,
        "m3Pa/molK": 8.314472,
        "cm3atm/molK": 82.05745,
        "m3bar/molK": 8.3145*10**-5
    }
    if R is None:
        R = R_units[Runit]

    #Raolts Law: Using P = xi * Psat(T)
    if T is not None and x is not None and P is None:
        Psat, Punit = get_antoine(component, T=T)
        return x * Psat, Punit
    #Raoults Law: Using T = Tsat* (P/x)
    if P is not None and x is not None and T is None:
        Tsat, Tunit = get_antoine(component, P=P/x)
        return Tsat, Tunit
    #Ideal Gas Law: PV = nRT
    if T is not None and n is not None and V is not None and P is None:
        P = n * R * T/V
        return P, "Pa"
    if P is not None and V is not None and T is not None and n is None:
        n = (P * V)/(R * T)
        return n, "mol"
    if P is not None and n is not None and T is not None and V is None:
        V = n * R * T/P
        return V, "m3"
    if P is not None and n is not None and V is not None and T is None:
        T = (P * V)/(R * n)
        return T, "K"

    raise ValueError("Insufficient or conflicting inputs.")








