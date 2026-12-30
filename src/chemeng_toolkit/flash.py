"""Isothermal vapor-liquid flash for ideal mixtures.

Given a feed composition, temperature and pressure, find how much of the feed
vaporizes and the composition of each phase.

Assumptions
-----------
* Ideal liquid and ideal gas, so Raoult's law holds: y_i * P = x_i * Psat_i(T).
  Real mixtures of unlike molecules (acetone + ethanol, for example) deviate
  from this. Mixtures that form azeotropes need an activity-coefficient model.
* One liquid phase and one vapor phase, at equilibrium.
* T and P are fixed. No energy balance is solved, so the heat duty is not found.
* Every component is condensable. Dissolved gases need Henry's law instead.

Units: temperature in K, pressure in bar, compositions in mole fractions.
"""
import math
from dataclasses import dataclass

from .thermo import get_antoine


@dataclass(frozen=True)
class FlashResult:
    """Result of :func:`flash_isothermal`.

    phase is "liquid", "vapor" or "two-phase". In a single-phase result the
    composition of the missing phase is None.
    """
    T: float
    P: float
    z: dict
    phase: str
    vapor_fraction: float
    x: dict | None
    y: dict | None
    K: dict
    bubble_pressure: float
    dew_pressure: float

    @property
    def liquid_fraction(self):
        return 1.0 - self.vapor_fraction


def _check_positive(name, value):
    if not (math.isfinite(value) and value > 0):
        raise ValueError(f"{name} must be a positive number, got {value}")


def _check_composition(z):
    if not z:
        raise ValueError("The feed must contain at least one component")
    for component, fraction in z.items():
        if not (math.isfinite(fraction) and fraction >= 0):
            raise ValueError(f"Mole fraction of '{component}' must be >= 0, got {fraction}")
    total = sum(z.values())
    if abs(total - 1.0) > 1e-6:
        raise ValueError(f"Mole fractions must sum to 1, got {total}")


def _saturation_pressures(components, T):
    psat = {}
    for component in components:
        value, unit = get_antoine(component, T=T)
        if unit != "bar":
            raise ValueError(f"Expected the vapor pressure of '{component}' in bar, got {unit}")
        psat[component] = value
    return psat


def rachford_rice(z, K):
    """Solve the Rachford-Rice equation for the vapor fraction V.

        sum( z_i * (K_i - 1) / (1 + V * (K_i - 1)) ) = 0

    The left side always decreases as V increases, so bisection between 0 and 1
    finds the only root. Raises ValueError if the feed is not two-phase.
    """
    def residual(V):
        return sum(z[c] * (K[c] - 1) / (1 + V * (K[c] - 1)) for c in z)

    low, high = 0.0, 1.0
    if not residual(low) > 0 > residual(high):
        raise ValueError("No two-phase solution: the feed is a single phase at these K-values")

    while True:
        V = (low + high) / 2
        if V in (low, high):  # no floating-point number left between the bounds
            return V
        if residual(V) > 0:
            low = V
        else:
            high = V


def flash_isothermal(z, T, P, psat=None):
    """Flash a feed at fixed temperature and pressure.

    Parameters
    ----------
    z : dict
        Feed mole fractions by component name, e.g. {"Acetone": 0.6, "Ethanol": 0.4}.
    T : float
        Temperature in K.
    P : float
        Pressure in bar.
    psat : dict, optional
        Vapor pressures in bar at T. By default they come from get_antoine.

    Returns
    -------
    FlashResult
    """
    _check_positive("T", T)
    _check_positive("P", P)
    _check_composition(z)

    if psat is None:
        psat = _saturation_pressures(z, T)
    else:
        missing = [c for c in z if c not in psat]
        if missing:
            raise ValueError(f"No vapor pressure given for {missing}")
    for c in z:
        _check_positive(f"Vapor pressure of '{c}'", psat[c])

    z = dict(z)
    K = {c: psat[c] / P for c in z}
    # Above the bubble pressure nothing boils; below the dew pressure nothing condenses.
    bubble_pressure = sum(z[c] * psat[c] for c in z)
    dew_pressure = 1.0 / sum(z[c] / psat[c] for c in z)

    present = [psat[c] for c in z if z[c] > 0]
    if min(present) == max(present) and math.isclose(P, present[0], rel_tol=1e-9):
        raise ValueError(
            "The feed boils at a single pressure and P equals it, so T and P "
            "do not determine the vapor fraction"
        )

    if P >= bubble_pressure:
        phase, V, x, y = "liquid", 0.0, dict(z), None
    elif P <= dew_pressure:
        phase, V, x, y = "vapor", 1.0, None, dict(z)
    else:
        phase = "two-phase"
        V = rachford_rice(z, K)
        x = {c: z[c] / (1 + V * (K[c] - 1)) for c in z}
        y = {c: K[c] * x[c] for c in z}

    return FlashResult(
        T=T, P=P, z=z, phase=phase, vapor_fraction=V, x=x, y=y, K=K,
        bubble_pressure=bubble_pressure, dew_pressure=dew_pressure,
    )
