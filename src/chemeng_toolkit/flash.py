"""Isothermal vapor-liquid flash for ideal and non-ideal liquid mixtures.

Given a feed composition, temperature and pressure, find how much of the feed
vaporizes and the composition of each phase.

Assumptions
-----------
* Ideal gas, and y_i * P = x_i * gamma_i * Psat_i(T) for each component.
  By default gamma_i = 1, which is Raoult's law. Real mixtures of unlike
  molecules (acetone + ethanol, for example) deviate from this, so pass an
  activity-coefficient model such as thermo.NRTL for them.
* One liquid phase and one vapor phase, at equilibrium. A liquid that splits
  into two layers is not modeled, and raises ValueError.
* T and P are fixed. No energy balance is solved, so the heat duty is not found.
* Every component is condensable. Dissolved gases need Henry's law instead.

Units: temperature in K, pressure in bar, compositions in mole fractions.
"""
import math
from dataclasses import dataclass

from .thermo import get_antoine

MAX_ITERATIONS = 10_000


@dataclass(frozen=True)
class FlashResult:
    """Result of :func:`flash_isothermal`.

    phase is "liquid", "vapor" or "two-phase". In a single-phase result the
    composition of the missing phase is None.

    gamma holds the activity coefficients in the liquid, all 1 for an ideal
    mixture. If the feed is all vapor, gamma and K describe the first drop of
    liquid that would form at the dew pressure.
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
    gamma: dict | None = None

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


def _ideal(x, T):
    return dict.fromkeys(x, 1.0)


def _normalize(amounts):
    total = sum(amounts.values())
    return {c: amount / total for c, amount in amounts.items()}


def _converge(update, x):
    """Repeat x = update(x) until the liquid composition x stops changing."""
    step, last_change = 1.0, math.inf
    for _ in range(MAX_ITERATIONS):
        new = update(x)
        change = max(abs(new[c] - x[c]) for c in x)
        if change < 1e-13:
            return new
        # Growing changes mean the estimates are overshooting, so take half steps.
        if change >= last_change:
            step = 0.5
        x = {c: x[c] + step * (new[c] - x[c]) for c in x}
        last_change = change
    raise RuntimeError(
        "The liquid composition did not converge. Check the activity model's parameters"
    )


def _dew_liquid(z, psat, gamma_at):
    """Composition of the first drop of liquid to condense from a vapor z."""
    def update(x):
        gamma = gamma_at(x)
        return _normalize({c: z[c] / (gamma[c] * psat[c]) for c in z})

    return _converge(update, z)


def _two_phase_liquid(z, psat, P, gamma_at, x):
    """Liquid composition of a two-phase feed, starting from the estimate x."""
    def update(x):
        gamma = gamma_at(x)
        K = {c: gamma[c] * psat[c] / P for c in z}
        # An early estimate can put the feed just outside the two-phase region.
        if sum(z[c] * K[c] for c in z) <= 1:
            return dict(z)
        if sum(z[c] / K[c] for c in z) <= 1:
            V = 1.0
        else:
            V = rachford_rice(z, K)
        return _normalize({c: z[c] / (1 + V * (K[c] - 1)) for c in z})

    return _converge(update, x)


def _splits(x, gamma_at):
    """Whether a liquid x would form a second liquid (Michelsen's stability test).

    Starting from each nearly pure component, look for a second liquid W with the
    same activities as x. If its amounts add up to more than 1, splitting lowers
    the Gibbs energy.
    """
    present = [c for c in x if x[c] > 0]
    gamma = gamma_at(x)
    activity = {c: x[c] * gamma[c] for c in x}

    def amounts(w):
        gamma = gamma_at(w)
        return {c: activity[c] / gamma[c] for c in x}

    for start in present:
        w = {c: 1e-3 if c in present else 0.0 for c in x}
        w[start] = 1.0
        w = _converge(lambda w: _normalize(amounts(w)), _normalize(w))
        if sum(amounts(w).values()) > 1 + 1e-7:
            return True
    return False


def flash_isothermal(z, T, P, psat=None, activity=None):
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
    activity : callable, optional
        Activity-coefficient model for a non-ideal liquid, such as
        thermo.NRTL(z). It is called as activity(x, T) with x a dict of liquid
        mole fractions, and returns a dict of activity coefficients. By default
        the liquid is ideal.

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
    model = _ideal if activity is None else activity

    def gamma_at(x):
        return model(x, T)

    # Above the bubble pressure nothing boils; below the dew pressure nothing condenses.
    gamma_bubble = gamma_at(z)
    bubble_pressure = sum(z[c] * gamma_bubble[c] * psat[c] for c in z)
    x_dew = _dew_liquid(z, psat, gamma_at)
    gamma_dew = gamma_at(x_dew)
    dew_pressure = 1.0 / sum(z[c] / (gamma_dew[c] * psat[c]) for c in z)

    # True for a pure component and at an azeotrope
    single_pressure = math.isclose(bubble_pressure, dew_pressure, rel_tol=1e-9)
    if single_pressure and math.isclose(P, bubble_pressure, rel_tol=1e-9):
        raise ValueError(
            "The feed boils at a single pressure and P equals it, so T and P "
            "do not determine the vapor fraction"
        )

    if P >= bubble_pressure:
        phase, V, x, y, gamma = "liquid", 0.0, dict(z), None, gamma_bubble
    elif P <= dew_pressure:
        phase, V, x, y, gamma = "vapor", 1.0, None, dict(z), gamma_dew
    else:
        phase = "two-phase"
        x = _two_phase_liquid(z, psat, P, gamma_at, x_dew)
        gamma = gamma_at(x)

    # The liquid to check: the one present, or the first drop from an all-vapor feed
    if activity is not None and _splits(x_dew if x is None else x, gamma_at):
        raise ValueError(
            "The activity model predicts that the liquid splits into two phases. "
            "This flash models one liquid phase only"
        )

    K = {c: gamma[c] * psat[c] / P for c in z}
    if phase == "two-phase":
        V = rachford_rice(z, K)
        x = {c: z[c] / (1 + V * (K[c] - 1)) for c in z}
        y = {c: K[c] * x[c] for c in z}

    return FlashResult(
        T=T, P=P, z=z, phase=phase, vapor_fraction=V, x=x, y=y, K=K,
        bubble_pressure=bubble_pressure, dew_pressure=dew_pressure, gamma=gamma,
    )
