"""Draw the T-x-y diagram for isobutane and butane at 5 bar with Raoult's law.

Run from the repository root:

    python examples/plot_txy.py

The plot is saved as txy_isobutane_butane.png in the current folder.
"""

import matplotlib

matplotlib.use("Agg")  # save to a file, no display needed
import matplotlib.pyplot as plt
import numpy as np

from chemeng_toolkit.thermo import get_antoine

LIGHT, HEAVY = "Isobutane", "Butane"
P = 5.0  # bar

# Boiling point of each pure component at P sets the temperature range.
T_light, _ = get_antoine(LIGHT, P=P)
T_heavy, _ = get_antoine(HEAVY, P=P)
T = np.linspace(T_light, T_heavy, 50)

# Vapor pressures (bar) at each temperature.
psat_light = np.array([get_antoine(LIGHT, T=t)[0] for t in T])
psat_heavy = np.array([get_antoine(HEAVY, T=t)[0] for t in T])

# Raoult's law: P = x*Psat_light + (1 - x)*Psat_heavy, then y = x*Psat_light/P.
x = (P - psat_heavy) / (psat_light - psat_heavy)
y = x * psat_light / P

print(f"{LIGHT} boils at {T_light:.1f} K and {HEAVY.lower()} at {T_heavy:.1f} K at {P:g} bar.")

# An equimolar liquid starts to boil where x = 0.5. x falls as T rises, so
# reverse both arrays for np.interp, which needs increasing x values.
T_bubble = np.interp(0.5, x[::-1], T[::-1])
y_bubble = np.interp(T_bubble, T, y)
print(f"A 50/50 liquid starts to boil at {T_bubble:.1f} K; the first vapor is {y_bubble:.0%} {LIGHT.lower()}.")

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.fill_betweenx(T, x, y, color="#efefef", linewidth=0)
ax.plot(x, T, color="#257de0", linewidth=2, label="Bubble point (liquid)")
ax.plot(y, T, color="#f47230", linewidth=2, label="Dew point (vapor)")
ax.plot([0.5, y_bubble], [T_bubble, T_bubble], "o--", color="#666666", linewidth=1, markersize=6)
ax.annotate(f"50/50 liquid boils at {T_bubble:.1f} K", (0.5, T_bubble),
            xytext=(-8, -10), textcoords="offset points", ha="right", va="top", color="#191919")
ax.set_xlim(0, 1)
ax.set_xlabel(f"Mole fraction {LIGHT.lower()}")
ax.set_ylabel("Temperature (K)")
ax.set_title(f"{LIGHT} and {HEAVY.lower()} at {P:g} bar", loc="left")
ax.grid(color="#e6e6e6", linewidth=0.6)
ax.set_axisbelow(True)
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, loc="upper right")
fig.tight_layout()
fig.savefig("txy_isobutane_butane.png", dpi=200)
print("Saved txy_isobutane_butane.png")
