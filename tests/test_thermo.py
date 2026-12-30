"""Check the property functions against cited values, units and bad inputs."""

import csv
import importlib.util
import json
import warnings
from pathlib import Path

import numpy as np
import pytest

from chemeng_toolkit.thermo import get_antoine, get_cp, get_raoults
from chemeng_toolkit.thermo.antoine import ANT_DATA
from chemeng_toolkit.thermo.cp import CP_DATA

HERE = Path(__file__).parent
PROCESSED = HERE.parent / "src" / "chemeng_toolkit" / "data" / "processed"
ATM = 1.01325  # bar


def read_reference(name):
    with open(HERE / name, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


BOILING_POINTS = read_reference("reference_boiling_points.csv")
HEAT_CAPACITIES = read_reference("reference_heat_capacity.csv")


# Cited values

@pytest.mark.filterwarnings("ignore:.*extrapolated")
@pytest.mark.parametrize("ref", BOILING_POINTS, ids=lambda r: r["Component"])
def test_boiling_point_matches_reference(ref):
    T, unit = get_antoine(ref["Component"], P=ATM)
    assert unit == "K"
    assert T == pytest.approx(float(ref["Tb"]), abs=float(ref["tolerance"]))


@pytest.mark.parametrize("ref", HEAT_CAPACITIES, ids=lambda r: f"{r['Component']}-{r['T']}")
def test_heat_capacity_matches_reference(ref):
    assert get_cp(ref["Component"], float(ref["T"])) == pytest.approx(float(ref["Cp"]))


def test_every_compound_has_a_reference():
    assert {r["Component"] for r in BOILING_POINTS} == set(ANT_DATA)
    # Ammonia and bromine have only Shomate coefficients, tested below
    assert {r["Component"] for r in HEAT_CAPACITIES} | {"Ammonia", "Bromine"} == set(CP_DATA)


@pytest.mark.parametrize(
    "component, T, expected",
    [
        # NIST WebBook Shomate equation (Chase, 1998), worked by hand at t = 1 and t = 4
        ("Ammonia", 1000, 19.99563 + 49.77119 - 15.37599 + 1.921168 + 0.189174),
        ("Bromine", 1000, 38.52723 - 1.976835 + 1.526107 - 0.198398 - 0.185815),
        ("Ammonia", 4000, 52.02427 + 18.48801*4 - 3.765128*16 + 0.248541*64 - 12.45799/16),
        ("Bromine", 4000, 34.99288 + 9.252248*4 - 2.361588*16 + 0.154336*64 - 43.07637/16),
        ("Acetylene", 4000, 67.47244 + 11.7511*4 - 2.02147*16 + 0.136195*64 - 9.806418/16),
    ],
)
def test_shomate_covers_low_and_high_ranges(component, T, expected):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert get_cp(component, T) == pytest.approx(expected)


# Data files

def test_antoine_ranges_are_physical():
    for component, ranges in ANT_DATA.items():
        for r in ranges:
            assert 0 < r["Tmin"] < r["Tmax"], component
            assert r["Tmin"] + r["C"] > 0, component
            assert r["Source"], component


@pytest.mark.parametrize("name, data", [("antoine_processed", ANT_DATA), ("cp_processed", CP_DATA)])
def test_processed_json_matches_raw_csv(name, data):
    spec = importlib.util.spec_from_file_location(name, PROCESSED / f"{name}.py")
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    built = json.loads(json.dumps(script.build()))
    for component in built:
        if "poly" in built[component]:  # fitted, so the last digits vary by platform
            coeffs = built[component]["poly"].pop("coeffs")
            stored = data[component]["poly"]
            assert coeffs == pytest.approx(stored["coeffs"], rel=1e-6)
            built[component]["poly"]["coeffs"] = stored["coeffs"]
    assert built == data


# Antoine behaviour

@pytest.mark.filterwarnings("ignore:.*extrapolated")
@pytest.mark.parametrize("component", sorted(ANT_DATA))
def test_pressure_and_temperature_agree(component):
    T, _ = get_antoine(component, P=ATM)
    P, unit = get_antoine(component, T=T)
    assert unit == "bar"
    assert P == pytest.approx(ATM, rel=0.02)


def test_overlapping_ranges_use_the_one_furthest_from_its_edges():
    # 300 K is 2 K inside one benzene fit and 12 K inside the better one
    assert get_antoine("Benzene", T=300)[0] == pytest.approx(
        10 ** (4.01814 - 1203.835 / (300 - 53.226))
    )


def test_antoine_out_of_range_extrapolates_and_warns():
    with pytest.warns(UserWarning) as caught:
        P, _ = get_antoine("Acetone", T=250)
    assert P == pytest.approx(10 ** (4.42448 - 1312.253 / (250 - 32.445)))
    message = str(caught[0].message)
    assert "Acetone: T = 250.00 K is 9.2 K outside" in message
    assert "(259.16-507.6 K)" in message
    assert "extrapolated" in message


def test_tsat_out_of_range_warns():
    with pytest.warns(UserWarning, match=r"Acetone: T = \d+\.\d\d K is \d+\.\d K outside"):
        get_antoine("Acetone", P=0.001)


def test_in_range_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        get_antoine("Acetone", T=300)
        get_antoine("Acetone", P=1)
        get_cp("Ethanol", 298)


def test_antoine_input_errors():
    with pytest.raises(ValueError, match="either temperature"):
        get_antoine("Acetone")
    with pytest.raises(ValueError, match="No Antoine data"):
        get_antoine("Ammonium Nitrate", T=300)  # removed: no citable coefficients
    with pytest.raises(ValueError, match="too low"):
        get_antoine("Acetone", T=20)
    with pytest.raises(ValueError, match="too high"):
        get_antoine("Acetone", P=1e6)


@pytest.mark.parametrize("bad", [0, -5, float("nan"), [300, -1]])
def test_non_physical_inputs_are_rejected(bad):
    with pytest.raises(ValueError, match="above zero"):
        get_antoine("Acetone", T=bad)
    with pytest.raises(ValueError, match="above zero"):
        get_antoine("Acetone", P=bad)
    with pytest.raises(ValueError, match="above zero"):
        get_cp("Ethanol", bad)


# Heat capacity behaviour

def test_cp_interpolates_between_table_rows():
    assert get_cp("Ethanol", 350) == pytest.approx((65.49 + 81.22) / 2)


@pytest.mark.parametrize("T, expected", [(20, 37.12), (4000, 189.0)])
def test_cp_out_of_range_uses_nearest_end_and_warns(T, expected):
    with pytest.warns(UserWarning, match="Ethanol: .* outside the Cp data.*nearest end"):
        assert get_cp("Ethanol", T) == expected


def test_cp_unknown_component():
    with pytest.raises(ValueError, match="No Cp data"):
        get_cp("Not a compound", 300)


# Arrays

def test_arrays_match_single_values():
    T = [280, 330, 400]
    P, _ = get_antoine("Ethanol", T=T)
    assert P == pytest.approx([get_antoine("Ethanol", T=t)[0] for t in T])
    Tsat, _ = get_antoine("Ethanol", P=np.array([[0.5, 1.0], [2.0, 5.0]]))
    assert Tsat.shape == (2, 2)
    assert get_cp("Ethanol", T) == pytest.approx([get_cp("Ethanol", t) for t in T])


def test_single_values_return_plain_floats():
    assert type(get_antoine("Ethanol", T=330)[0]) is float
    assert type(get_cp("Ethanol", 330)) is float


def test_array_gives_one_warning():
    with pytest.warns(UserWarning) as caught:
        get_antoine("Acetone", T=[200, 210, 300])
    assert len(caught) == 1


# Raoult's law and the ideal gas law

def test_raoults_law():
    psat, _ = get_antoine("Acetone", T=320)
    assert get_raoults("Acetone", T=320, x=0.4) == (pytest.approx(0.4 * psat), "bar")
    T, unit = get_raoults("Acetone", P=0.4 * psat, x=0.4)
    assert (T, unit) == (pytest.approx(320), "K")
    P, _ = get_raoults("Acetone", T=320, x=[0, 0.5, 1])
    assert P == pytest.approx([0, psat / 2, psat])


@pytest.mark.parametrize(
    "Runit, P, V, Punit, Vunit",
    [  # one mole at 273.15 K and 1 atm fills 22.414 L
        ("J/molK", 101325, 0.022413970, "Pa", "m3"),
        ("m3Pa/molK", 101325, 0.022413970, "Pa", "m3"),
        ("m3bar/molK", 1.01325, 0.022413970, "bar", "m3"),
        ("Latm/molK", 1, 22.413970, "atm", "L"),
        ("cm3atm/molK", 1, 22413.970, "atm", "cm3"),
        ("LmmHg/molK", 760, 22.413970, "mmHg", "L"),
    ],
)
def test_ideal_gas_units(Runit, P, V, Punit, Vunit):
    T = 273.15
    close = lambda value: pytest.approx(value, rel=1e-6)
    assert get_raoults(None, T=T, n=1, V=V, Runit=Runit) == (close(P), Punit)
    assert get_raoults(None, T=T, n=1, P=P, Runit=Runit) == (close(V), Vunit)
    assert get_raoults(None, T=T, P=P, V=V, Runit=Runit) == (close(1), "mol")
    assert get_raoults(None, n=1, P=P, V=V, Runit=Runit) == (close(T), "K")


def test_raoults_input_errors():
    with pytest.raises(ValueError, match="Unknown Runit"):
        get_raoults(None, T=300, n=1, V=1, Runit="BTU")
    with pytest.raises(ValueError, match="between 0 and 1"):
        get_raoults("Acetone", T=300, x=1.2)
    with pytest.raises(ValueError, match="above zero"):
        get_raoults("Acetone", P=1, x=0)
    with pytest.raises(ValueError, match="Insufficient"):
        get_raoults("Acetone", T=300)
