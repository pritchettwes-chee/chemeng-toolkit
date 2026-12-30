"""Check that the installed package imports, finds its data and calculates."""

from importlib.resources import files

import pytest

import chemeng_toolkit
from chemeng_toolkit.thermo import get_antoine, get_cp, get_raoults


def test_version():
    assert chemeng_toolkit.__version__


@pytest.mark.parametrize(
    "path",
    [
        "raw/antoine_raw.csv",
        "raw/cp_shomate_raw.csv",
        "raw/cp_table_raw.csv",
        "processed/antoine_processed.json",
        "processed/cp_processed.json",
    ],
)
def test_data_files_are_installed(path):
    assert files("chemeng_toolkit").joinpath("data", path).is_file()


def test_ethanol_boils_near_351_K_at_1_atm():
    T, unit = get_antoine("Ethanol", P=1.01325)
    assert unit == "K"
    assert T == pytest.approx(351.5, abs=1)


def test_raoults_law_scales_vapor_pressure():
    psat, unit = get_antoine("Ethanol", T=340)
    assert get_raoults("Ethanol", T=340, x=0.5) == (pytest.approx(psat / 2), unit)


def test_heat_capacity_is_positive():
    assert get_cp("Ethanol", 298) > 0


def test_unknown_component_is_rejected():
    with pytest.raises(ValueError):
        get_antoine("Not a compound", T=300)
