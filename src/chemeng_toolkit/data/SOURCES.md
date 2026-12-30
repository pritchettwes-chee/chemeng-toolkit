# Where the property data comes from

Checked in December 2026.

## Vapor pressure (`raw/antoine_raw.csv`)

The equation is log10(P) = A - B/(T + C), with P in bar and T in K. The `Source`
column gives the origin of each row.

- **NIST WebBook** for most rows, copied as printed.
- **Landolt-Börnstein IV/20** for acrylic acid (2-propenoic acid) and
  1,2-butadiene, and for one extra row each for hexane and 1-butene. The numbers
  come from `Landolt_antoine_V20.tsv` in the
  [chemicals](https://github.com/CalebBell/chemicals) package, version 1.5.2,
  converted from ln(P in Pa) to log10(P in bar).

Why those four differ from NIST:

- NIST lists no Antoine coefficients for acrylic acid.
- The NIST row for 1,2-butadiene gives a boiling point of 292 K, but three of the
  four boiling points on the same page are 283.5 to 284.1 K.
- The NIST row for hexane is 15% off near 265 K, and the one for 1-butene is 28%
  off near 196 K, compared with both Landolt-Börnstein and Perry's Handbook.

### Not included

**Ammonium nitrate** has no Antoine coefficients in the NIST WebBook or in the
`chemicals` package. It breaks down into ammonia and nitric acid as it
vaporizes. The earlier row had no traceable source and was removed.

### Known limits

- Ethanol from about 366 to 514 K is about 6% below Perry's Handbook.
- Butanoic acid near 293 K is about 50% above Perry's Handbook. The difference
  is about 5% at 358 K.
- Bromine freezes near 266 K. Below that, its row is not a liquid vapor pressure.

## NRTL activity-coefficient parameters (`raw/nrtl_raw.csv`)

The parameters are A12 = g12 - g22 and A21 = g21 - g11 in cal/mol, with
tau = A/(RT). They were fitted to 1 atm data in the DECHEMA Vapor-Liquid
Equilibrium Data Collection (Gmehling and Onken). The `Source` column gives the
page. The numbers come from the ChemSep file `nrtl.ipd` (Kooijman and Taylor,
2008) in the [thermo](https://github.com/CalebBell/thermo) package, version
0.6.1. The printed DECHEMA pages were not checked.

Each pair was compared with other published data at 1 atm:

| Pair | Compared with | Result |
|---|---|---|
| Acetone and ethanol | 19 points from [Ku and Tu, 2005](https://trc.nist.gov/ThermoML/10.1016/j.fluid.2005.01.007.html) | Average error 0.24 K in boiling point and 0.007 in vapor mole fraction. Raoult's law gives 3.3 K and 0.042 |
| Ethanol and benzene | [Azeotrope](https://en.wikipedia.org/wiki/Azeotrope_tables) at 68.2 °C, 44.8 mol% ethanol | 68.4 °C, 44.9 mol% ethanol |

### Not included

The same ChemSep file has these pairs, left out for the reasons given:

- **Ethanol and hexane:** the parameters predict two liquid layers between 273
  and 350 K, which this flash cannot model.
- **Ethanol and 2-butanol:** boiling points were further from
  [measured values](https://www.academia.edu/67782890/Isobaric_Vapor_Liquid_Equilibria_for_Binary_and_Ternary_Systems_Composed_of_Ethanol_Acetone_and_2_Butanol_at_Atmospheric_Pressure)
  than with Raoult's law.
- **Ethanol and acetic acid:** acetic acid pairs up in the vapor, so the
  ideal gas assumption fails.
- **Acetone and benzene, ethanol and aniline, benzene and aniline:** no measured
  data was found to check them against.

## Heat capacity (`raw/cp_table_raw.csv`, `raw/cp_shomate_raw.csv`)

Ideal gas values from the NIST WebBook. Every row was compared with the page for
its compound.
