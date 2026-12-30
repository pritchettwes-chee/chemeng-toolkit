# chemeng-toolkit

[![Tests](https://github.com/pritchettwes-chee/chemeng-toolkit/actions/workflows/tests.yml/badge.svg)](https://github.com/pritchettwes-chee/chemeng-toolkit/actions/workflows/tests.yml)

A Python library for chemical engineering property calculations. Look up vapor
pressures, boiling points and heat capacities for common compounds, then use
them in flash, phase equilibrium and ideal gas problems.

![T-x-y diagram of isobutane and butane at 5 bar, showing the bubble point and dew point curves](docs/images/txy_isobutane_butane.png)

*Boiling diagram for an isobutane and butane mixture, drawn by the
[worked example](#worked-example-a-boiling-diagram) below.*

## What works today

| Function | What it does |
|---|---|
| `get_antoine` | Vapor pressure at a temperature, or boiling temperature at a pressure, from the Antoine equation |
| `get_cp` | Ideal gas heat capacity at a temperature |
| `get_raoults` | Partial pressure or temperature from Raoult's law, or the missing variable in the ideal gas law |
| `flash_isothermal` | How much of a mixture vaporizes at a fixed temperature and pressure, and what each phase contains |
| `NRTL` | Activity coefficients for non-ideal liquid mixtures, for use in the flash |

The three property functions accept a single number or a NumPy array. The data covers
22 compounds for vapor pressure and 20 for heat capacity, mostly small organics.

Reactor models, optimization and data analysis are not built yet.

## Install

You need Python 3.11 or newer and Git.

```bash
git clone https://github.com/pritchettwes-chee/chemeng-toolkit.git
cd chemeng-toolkit
python -m venv .venv
source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install ".[plot]"
```

The `plot` option adds Matplotlib, which the worked example needs. Use
`pip install .` if you only want the calculations.

## Quick start

```python
from chemeng_toolkit.thermo import get_antoine, get_cp, get_raoults

# Vapor pressure of acetone at 300 K
P, unit = get_antoine("Acetone", T=300)
print(f"{P:.3f} {unit}")  # 0.331 bar

# Boiling point of acetone at 1 atm (1.01325 bar)
T, unit = get_antoine("Acetone", P=1.01325)
print(f"{T:.1f} {unit}")  # 329.4 K

# Heat capacity of ammonia gas at 500 K, in J/(mol K)
print(f"{get_cp('Ammonia', T=500):.1f}")  # 42.0

# Partial pressure of butane over a liquid that is 40 mol% butane at 300 K
P, unit = get_raoults("Butane", T=300, x=0.4)
print(f"{P:.3f} {unit}")  # 1.028 bar
```

Temperatures are in kelvin and Antoine pressures are in bar.

A flash calculation takes the feed as mole fractions:

```python
from chemeng_toolkit.flash import flash_isothermal

# 60 mol% acetone and 40 mol% ethanol at 65 °C and 1 atm
result = flash_isothermal({"Acetone": 0.6, "Ethanol": 0.4}, T=338.15, P=1.01325)

print(result.phase)                    # two-phase
print(f"{result.vapor_fraction:.4f}")  # 0.2317
print(f"{result.x['Acetone']:.4f}")    # 0.5565 in the liquid
print(f"{result.y['Acetone']:.4f}")    # 0.7442 in the vapor
```

That result assumes an ideal mixture. Acetone and ethanol are unlike molecules, so
add an activity-coefficient model:

```python
from chemeng_toolkit.thermo import NRTL

feed = {"Acetone": 0.6, "Ethanol": 0.4}
model = NRTL(feed)

print(flash_isothermal(feed, T=338.15, P=1.01325, activity=model).phase)  # vapor

# 3 °C cooler, some of it condenses
result = flash_isothermal(feed, T=335.15, P=1.01325, activity=model)
print(f"{result.vapor_fraction:.2f}")      # 0.42
print(f"{result.gamma['Ethanol']:.2f}")    # 1.18, where 1 is ideal
```

At 65 °C the ideal calculation leaves 77% of the feed liquid, but measured data
shows that it is all vapor. Against 19 measured boiling points at 1 atm
([Ku and Tu, 2005](https://trc.nist.gov/ThermoML/10.1016/j.fluid.2005.01.007.html)),
the average error is 0.24 K with NRTL and 3.3 K with Raoult's law.

NRTL parameters are built in for acetone with ethanol and for ethanol with benzene.
For other mixtures, pass your own with
`NRTL(feed, parameters={(name1, name2): (A12, A21, alpha)})`, in cal/mol.

[notebooks/02_flash.ipynb](notebooks/02_flash.ipynb) checks the ideal case against a
published answer and the NRTL case against measured data, and [examples/run_flash.py](examples/run_flash.py) runs it at
three pressures.

## Worked example: a boiling diagram

Isobutane and butane are similar molecules, so their mixtures follow Raoult's
law closely. At what temperature does a 50/50 liquid mixture start to boil at
5 bar, and what is in the first vapor?

At each temperature *T*, the liquid fraction *x* and vapor fraction *y* of
isobutane that coexist at pressure *P* are

$$x = \frac{P - P^{sat}_{butane}}{P^{sat}_{isobutane} - P^{sat}_{butane}} \qquad y = \frac{x P^{sat}_{isobutane}}{P}$$

`get_antoine` supplies both vapor pressures, and the boiling points that set the
temperature range:

```python
import numpy as np
from chemeng_toolkit.thermo import get_antoine

P = 5.0  # bar
T_isobutane, _ = get_antoine("Isobutane", P=P)
T_butane, _ = get_antoine("Butane", P=P)
T = np.linspace(T_isobutane, T_butane, 50)

psat_isobutane, _ = get_antoine("Isobutane", T=T)
psat_butane, _ = get_antoine("Butane", T=T)

x = (P - psat_butane) / (psat_isobutane - psat_butane)
y = x * psat_isobutane / P
```

The full script, [examples/plot_txy.py](examples/plot_txy.py), also draws the
plot at the top of this page. Run it from the repository folder:

```bash
python examples/plot_txy.py
```

```text
Isobutane boils at 311.0 K and butane at 323.5 K at 5 bar.
A 50/50 liquid starts to boil at 316.8 K; the first vapor is 58% isobutane.
Saved txy_isobutane_butane.png
```

The vapor holds more isobutane than the liquid because isobutane boils at the
lower temperature. That difference is what a distillation column uses to
separate the two.

## Limits

- `get_raoults` assumes an ideal mixture, and so does the flash calculation unless you
  give it an activity model.
- The built-in NRTL parameters were fitted to data at 1 atm. Expect larger errors far
  from those boiling temperatures.
- The flash calculation models one liquid phase. It raises an error if
  the activity model predicts that the liquid splits into two layers.
- The flash calculation fixes temperature and pressure. It does not find the heat
  required.
- The property data covers a limited temperature range for each compound. The
  functions warn you when you go outside it.
- Results are meant for coursework and estimates. Check values against a primary
  source before using them in a design.

## Data

Most values come from the NIST Chemistry WebBook.
[SOURCES.md](src/chemeng_toolkit/data/SOURCES.md) lists where each set comes from
and its known limits.
