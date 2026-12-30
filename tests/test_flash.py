"""Tests for the ideal isothermal flash.

Published reference: J. C. Kantor, CBE20255, notebook 07.09, "Isothermal Flash
and the Rachford-Rice Equation" (65 degC, 760 mmHg).
https://nbviewer.jupyter.org/github/jckantor/CBE20255/blob/master/notebooks/07.09-Isothermal-Flash-and-the-Rachford-Rice-Equation.ipynb
"""
import pytest

from chemeng_toolkit.flash import flash_isothermal, rachford_rice
from chemeng_toolkit.thermo import get_antoine, get_raoults

T = 338.15
P = 1.01325
FEED = {"Acetone": 0.6, "Ethanol": 0.4}

# Antoine constants printed in the reference (degC, mmHg)
KANTOR_ANTOINE = {
    "Acetone": (7.02447, 1161.0, 224.0),
    "Benzene": (6.89272, 1203.531, 219.888),
    "Toluene": (6.95805, 1346.773, 219.693),
    "Ethanol": (8.04494, 1554.3, 222.65),
}


def kantor_psat(component):
    A, B, C = KANTOR_ANTOINE[component]
    return 10 ** (A - B / (C + 65.0)) * 1.01325 / 760


def test_published_binary_with_toolkit_vapor_pressures():
    # The toolkit's NIST constants differ from the reference's, hence the tolerance.
    r = flash_isothermal(FEED, T, P)
    assert r.phase == "two-phase"
    assert r.vapor_fraction == pytest.approx(0.2317, abs=5e-4)
    assert r.x["Acetone"] == pytest.approx(0.5565, abs=5e-4)
    assert r.y["Acetone"] == pytest.approx(0.7444, abs=5e-4)


def test_published_four_component_with_published_vapor_pressures():
    z = {"Acetone": 0.6, "Benzene": 0.01, "Toluene": 0.01, "Ethanol": 0.38}
    r = flash_isothermal(z, T, P, psat={c: kantor_psat(c) for c in z})
    assert r.vapor_fraction == pytest.approx(0.2033, abs=6e-5)
    x = {"Acetone": 0.5615, "Benzene": 0.0109, "Toluene": 0.0119, "Ethanol": 0.4158}
    y = {"Acetone": 0.7511, "Benzene": 0.0067, "Toluene": 0.0026, "Ethanol": 0.2396}
    assert r.x == pytest.approx(x, abs=6e-5)
    assert r.y == pytest.approx(y, abs=6e-5)


# NIST WebBook Antoine rows used at 338.15 K (K, bar)
@pytest.mark.parametrize("component, A, B, C", [
    ("Acetone", 4.42448, 1312.253, -32.445),
    ("Ethanol", 5.24677, 1598.673, -46.424),
])
def test_vapor_pressures_match_nist(component, A, B, C):
    psat, unit = get_antoine(component, T=T)
    assert unit == "bar"
    assert psat == pytest.approx(10 ** (A - B / (T + C)))


def test_balances_and_raoults_law_close():
    r = flash_isothermal(FEED, T, P)
    assert sum(r.x.values()) == pytest.approx(1)
    assert sum(r.y.values()) == pytest.approx(1)
    for c in FEED:
        assert r.liquid_fraction * r.x[c] + r.vapor_fraction * r.y[c] == pytest.approx(FEED[c])
        partial_pressure, _ = get_raoults(c, T=T, x=r.x[c])
        assert r.y[c] * P == pytest.approx(partial_pressure)


def test_all_liquid():
    r = flash_isothermal(FEED, T, P=2.0)
    assert (r.phase, r.vapor_fraction, r.x, r.y) == ("liquid", 0.0, FEED, None)
    assert r.P > r.bubble_pressure


def test_all_vapor():
    r = flash_isothermal(FEED, T, P=0.5)
    assert (r.phase, r.vapor_fraction, r.x, r.y) == ("vapor", 1.0, None, FEED)
    assert r.P < r.dew_pressure


def test_phase_changes_at_bubble_and_dew_pressures():
    ref = flash_isothermal(FEED, T, P)
    assert flash_isothermal(FEED, T, ref.bubble_pressure).phase == "liquid"
    assert flash_isothermal(FEED, T, ref.dew_pressure).phase == "vapor"

    near_bubble = flash_isothermal(FEED, T, ref.bubble_pressure * (1 - 1e-8))
    near_dew = flash_isothermal(FEED, T, ref.dew_pressure * (1 + 1e-8))
    assert near_bubble.vapor_fraction == pytest.approx(0, abs=1e-5)
    assert near_dew.vapor_fraction == pytest.approx(1, abs=1e-5)


def test_pure_component():
    psat, _ = get_antoine("Acetone", T=T)
    assert flash_isothermal({"Acetone": 1.0}, T, psat * 1.01).phase == "liquid"
    assert flash_isothermal({"Acetone": 1.0}, T, psat * 0.99).phase == "vapor"
    with pytest.raises(ValueError, match="do not determine"):
        flash_isothermal({"Acetone": 1.0}, T, psat)


def test_component_with_zero_feed_is_ignored():
    r = flash_isothermal({**FEED, "Benzene": 0.0}, T, P)
    assert r.vapor_fraction == pytest.approx(flash_isothermal(FEED, T, P).vapor_fraction)
    assert r.x["Benzene"] == r.y["Benzene"] == 0


@pytest.mark.parametrize("z, T_, P_", [
    ({}, T, P),
    ({"Acetone": 0.6, "Ethanol": 0.3}, T, P),
    ({"Acetone": 1.2, "Ethanol": -0.2}, T, P),
    ({"Acetone": float("nan"), "Ethanol": 0.4}, T, P),
    (FEED, -5, P),
    (FEED, T, 0),
    ({"Not a compound": 1.0}, T, P),
])
def test_invalid_inputs(z, T_, P_):
    with pytest.raises(ValueError):
        flash_isothermal(z, T_, P_)


def test_missing_or_invalid_psat():
    with pytest.raises(ValueError, match="Ethanol"):
        flash_isothermal(FEED, T, P, psat={"Acetone": 1.3})
    with pytest.raises(ValueError, match="Ethanol"):
        flash_isothermal(FEED, T, P, psat={"Acetone": 1.3, "Ethanol": 0})


def test_rachford_rice_rejects_single_phase():
    with pytest.raises(ValueError, match="single phase"):
        rachford_rice(FEED, {"Acetone": 0.9, "Ethanol": 0.5})
