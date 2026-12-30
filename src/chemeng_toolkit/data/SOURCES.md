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

## Heat capacity (`raw/cp_table_raw.csv`, `raw/cp_shomate_raw.csv`)

Ideal gas values from the NIST WebBook. Every row was compared with the page for
its compound.
