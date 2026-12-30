"""Flash an acetone + ethanol feed at 65 degC and three pressures.

Run from the repository root after installing the package:
    python examples/run_flash.py
"""
from chemeng_toolkit.flash import flash_isothermal
from chemeng_toolkit.thermo import NRTL

FEED = {"Acetone": 0.6, "Ethanol": 0.4}
T = 65 + 273.15  # K


def report(result):
    print(f"\nT = {result.T:.2f} K, P = {result.P:.5g} bar: {result.phase}")
    print(f"  bubble pressure {result.bubble_pressure:.4f} bar, "
          f"dew pressure {result.dew_pressure:.4f} bar")
    print(f"  vapor fraction  {result.vapor_fraction:.4f}")
    for name, composition in (("liquid x", result.x), ("vapor y", result.y)):
        if composition is None:
            print(f"  {name:<9} (phase not present)")
        else:
            values = ", ".join(f"{c} {v:.4f}" for c, v in composition.items())
            print(f"  {name:<9} {values}")


if __name__ == "__main__":
    print("Feed:", ", ".join(f"{c} {v}" for c, v in FEED.items()))
    for pressure in (1.01325, 2.0, 0.5):  # two-phase, all liquid, all vapor
        report(flash_isothermal(FEED, T, pressure))

    # Acetone and ethanol are not an ideal mixture, so repeat with NRTL
    print("\nWith NRTL activity coefficients:")
    for temperature in (T, 335.15):
        report(flash_isothermal(FEED, temperature, 1.01325, activity=NRTL(FEED)))
