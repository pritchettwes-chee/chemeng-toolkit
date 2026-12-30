"""Tests for NRTL activity coefficients and the non-ideal flash.

Measured acetone + ethanol data (reference_acetone_ethanol_vle.csv, 101.3 kPa):
H.-C. Ku and C.-H. Tu, Fluid Phase Equilibria 231 (2005) 99-108.
https://trc.nist.gov/ThermoML/10.1016/j.fluid.2005.01.007.html

Ethanol + benzene azeotrope at 1 atm: 68.2 degC and 32.4 wt% ethanol
(Lange's Handbook 10th ed. and CRC Handbook 44th ed., as listed at
https://en.wikipedia.org/wiki/Azeotrope_tables).
"""
import csv
import math
from pathlib import Path

import pytest

from chemeng_toolkit.flash import flash_isothermal
from chemeng_toolkit.thermo import NRTL, get_antoine
from chemeng_toolkit.thermo.activity import NRTL_DATA

P = 1.01325
FEED = {"Acetone": 0.6, "Ethanol": 0.4}

with open(Path(__file__).with_name("reference_acetone_ethanol_vle.csv"), newline="") as f:
    MEASURED = [tuple(float(v) for v in row.values()) for row in csv.DictReader(f)]


def bubble_point(x, model):
    """Boiling temperature at 1 atm and vapor composition, by bisection on T."""
    low, high = 320.0, 360.0
    for _ in range(50):
        T = (low + high) / 2
        gamma = model(x, T)
        partial = {c: x[c] * gamma[c] * get_antoine(c, T=T)[0] for c in x}
        if sum(partial.values()) > P:
            high = T
        else:
            low = T
    return T, {c: p / P for c, p in partial.items()}


def ideal(x, T):
    return dict.fromkeys(x, 1.0)


def mean_errors(model):
    dT, dy = [], []
    for x, y, T in MEASURED:
        T_calc, y_calc = bubble_point({"Acetone": x, "Ethanol": 1 - x}, model)
        dT.append(abs(T_calc - T))
        dy.append(abs(y_calc["Acetone"] - y))
    return sum(dT) / len(dT), sum(dy) / len(dy)


def test_nrtl_matches_measured_boiling_points_and_vapor():
    dT, dy = mean_errors(NRTL(FEED))
    assert dT < 0.3
    assert dy < 0.01
    ideal_dT, ideal_dy = mean_errors(ideal)
    assert ideal_dT > 3
    assert ideal_dy > 0.04


def test_flash_matches_measured_tie_line():
    # Interpolate the measured x and y at 335.15 K, then apply the lever rule
    (x1, y1, T1), (x2, y2, T2) = next(
        (a, b) for a, b in zip(MEASURED, MEASURED[1:]) if a[2] >= 335.15 >= b[2]
    )
    f = (T1 - 335.15) / (T1 - T2)
    x, y = x1 + f * (x2 - x1), y1 + f * (y2 - y1)
    r = flash_isothermal(FEED, 335.15, P, activity=NRTL(FEED))
    assert r.phase == "two-phase"
    assert r.x["Acetone"] == pytest.approx(x, abs=0.03)
    assert r.y["Acetone"] == pytest.approx(y, abs=0.03)
    # Ideal mixing gets even the phase wrong here
    assert flash_isothermal(FEED, 335.15, P).phase == "liquid"


def test_65_degc_feed_is_all_vapor():
    # Measured: vapor with y = 0.609 condenses at 337.32 K, below 338.15 K
    assert flash_isothermal(FEED, 338.15, P, activity=NRTL(FEED)).phase == "vapor"


def test_ethanol_benzene_azeotrope():
    model = NRTL(["Ethanol", "Benzene"])
    low, high = 0.1, 0.9
    for _ in range(40):
        x = (low + high) / 2
        T, y = bubble_point({"Ethanol": x, "Benzene": 1 - x}, model)
        if y["Ethanol"] > x:
            low = x
        else:
            high = x
    published = (32.4 / 46.068) / (32.4 / 46.068 + 67.6 / 78.112)
    assert x == pytest.approx(published, abs=0.01)
    assert T == pytest.approx(68.2 + 273.15, abs=0.3)

    # The vapor and liquid are the same there, so T and P do not fix the split
    feed = {"Ethanol": x, "Benzene": 1 - x}
    r = flash_isothermal(feed, T, 2 * P, activity=model)
    assert r.dew_pressure == pytest.approx(r.bubble_pressure)
    with pytest.raises(ValueError, match="do not determine"):
        flash_isothermal(feed, T, r.bubble_pressure, activity=model)


TERNARY = {("a", "b"): (300, -100, 0.3), ("a", "c"): (900, 250, 0.2), ("b", "c"): (50, 700, 0.47)}


def test_ternary_matches_independent_implementation():
    # Made-up parameters. Expected values from thermo.nrtl.NRTL, thermo 0.6.1
    gamma = NRTL("abc", TERNARY)({"a": 0.2, "b": 0.3, "c": 0.5}, T=340)
    expected = {"a": 1.6905582065969345, "b": 1.183496502080229, "c": 1.327270101521597}
    assert gamma == pytest.approx(expected)


def test_pure_component_has_no_correction():
    gamma = NRTL(FEED)({"Acetone": 1.0, "Ethanol": 0.0}, T=335)
    assert gamma["Acetone"] == pytest.approx(1)
    assert gamma["Ethanol"] > 1


@pytest.mark.parametrize("A12, A21", [(400, 300), (-800, -850)])
def test_flash_balances_close(A12, A21):
    # The second set attracts strongly, which makes undamped iteration overshoot
    z = {"a": 0.46, "b": 0.54}
    psat = {"a": 2.4, "b": 4.9}
    model = NRTL("ab", {("a", "b"): (A12, A21, 0.3)})
    limits = flash_isothermal(z, 330, 1, psat=psat, activity=model)
    pressure = (limits.dew_pressure + limits.bubble_pressure) / 2
    r = flash_isothermal(z, 330, pressure, psat=psat, activity=model)
    gamma = model(r.x, 330)
    assert r.phase == "two-phase"
    assert sum(r.x.values()) == pytest.approx(1)
    assert sum(r.y.values()) == pytest.approx(1)
    for c in z:
        assert r.gamma[c] == pytest.approx(gamma[c])
        assert r.y[c] * pressure == pytest.approx(r.x[c] * gamma[c] * psat[c])
        assert r.liquid_fraction * r.x[c] + r.vapor_fraction * r.y[c] == pytest.approx(z[c])


def test_ideal_model_equals_default():
    default = flash_isothermal(FEED, 338.15, P)
    explicit = flash_isothermal(FEED, 338.15, P, activity=ideal)
    assert default.gamma == {"Acetone": 1.0, "Ethanol": 1.0}
    assert explicit.vapor_fraction == pytest.approx(default.vapor_fraction)


def test_parameters_can_be_given_in_either_order():
    x = {"Acetone": 0.3, "Ethanol": 0.7}
    A12, A21, alpha = NRTL_DATA["Ethanol", "Acetone"]
    swapped = NRTL(FEED, {("Acetone", "Ethanol"): (A21, A12, alpha)})
    assert swapped(x, 335) == pytest.approx(NRTL(FEED)(x, 335))


def test_missing_pair_is_an_error():
    with pytest.raises(ValueError, match="No NRTL parameters for 'Acetone' and 'Benzene'"):
        NRTL(["Acetone", "Ethanol", "Benzene"])


def test_model_and_feed_must_have_the_same_components():
    with pytest.raises(ValueError, match="covers"):
        flash_isothermal({"Acetone": 1.0}, 335, P, activity=NRTL(FEED))


def test_splitting_liquid_is_an_error():
    model = NRTL("ab", {("a", "b"): (3000, 3000, 0.2)})
    with pytest.raises(ValueError, match="splits into two phases"):
        flash_isothermal({"a": 0.3, "b": 0.7}, 330, 5, psat={"a": 1, "b": 1}, activity=model)


@pytest.mark.parametrize("bad", [math.nan, math.inf])
def test_non_finite_parameters(bad):
    with pytest.raises(ValueError, match="finite"):
        NRTL("ab", {("a", "b"): (bad, 1, 0.3)})
