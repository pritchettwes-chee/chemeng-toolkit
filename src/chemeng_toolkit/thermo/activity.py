"""Activity coefficients for non-ideal liquid mixtures.

An activity coefficient corrects Raoult's law for unlike molecules:

    y_i * P = x_i * gamma_i * Psat_i(T)

gamma_i = 1 is an ideal mixture. Above 1, the component escapes into the vapor
more readily than Raoult's law predicts.
"""
import csv
import math
import os
from itertools import combinations

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NRTL_PATH = os.path.join(BASE_DIR, "data", "raw", "nrtl_raw.csv")

R_CAL = 8.31446261815324 / 4.184  # cal/(mol K)


def _load_parameters():
    with open(NRTL_PATH, encoding="utf-8", newline="") as f:
        return {
            (row["Component1"], row["Component2"]):
                (float(row["A12"]), float(row["A21"]), float(row["alpha"]))
            for row in csv.DictReader(f)
        }


NRTL_DATA = _load_parameters()


class NRTL:
    """NRTL activity-coefficient model (Renon and Prausnitz, 1968).

        tau_ij = A_ij / (R * T)        G_ij = exp(-alpha_ij * tau_ij)

    Parameters
    ----------
    components : iterable of str
        Component names. A feed dictionary also works: NRTL(feed).
    parameters : dict, optional
        {(name1, name2): (A12, A21, alpha)} with A12 and A21 in cal/mol. These
        are used ahead of the built-in values, and can add pairs that the
        toolkit does not have.

    Every pair of components needs parameters. A missing pair raises
    ValueError, so that it is never treated as ideal without you knowing.

    Calling the model gives the activity coefficients:

        gamma = NRTL(["Acetone", "Ethanol"])({"Acetone": 0.4, "Ethanol": 0.6}, T=335)
    """

    def __init__(self, components, parameters=None):
        self.components = tuple(components)
        if len(set(self.components)) != len(self.components):
            raise ValueError("Each component must be listed once")

        self._A = {(c, c): 0.0 for c in self.components}
        self._alpha = {(c, c): 0.0 for c in self.components}
        for pair in combinations(self.components, 2):
            i, j = pair
            for source in (parameters or {}, NRTL_DATA):
                if (i, j) in source:
                    A_ij, A_ji, alpha = source[i, j]
                    break
                if (j, i) in source:
                    A_ji, A_ij, alpha = source[j, i]
                    break
            else:
                raise ValueError(
                    f"No NRTL parameters for '{i}' and '{j}'. "
                    "Pass them with parameters={(name1, name2): (A12, A21, alpha)}"
                )
            if not all(math.isfinite(v) for v in (A_ij, A_ji, alpha)):
                raise ValueError(f"NRTL parameters for '{i}' and '{j}' must be finite numbers")
            self._A[i, j], self._A[j, i] = A_ij, A_ji
            self._alpha[i, j] = self._alpha[j, i] = alpha

    def __call__(self, x, T):
        """Activity coefficients at liquid mole fractions x (a dict) and T in K."""
        if not (math.isfinite(T) and T > 0):
            raise ValueError(f"T must be a positive number, got {T}")
        if set(x) != set(self.components):
            raise ValueError(
                f"The model covers {sorted(self.components)}, but x has {sorted(x)}"
            )

        names = self.components
        tau = {pair: A / (R_CAL * T) for pair, A in self._A.items()}
        G = {pair: math.exp(-self._alpha[pair] * t) for pair, t in tau.items()}
        S = {j: sum(x[k] * G[k, j] for k in names) for j in names}
        C = {j: sum(x[k] * tau[k, j] * G[k, j] for k in names) / S[j] for j in names}
        return {
            i: math.exp(C[i] + sum(x[j] * G[i, j] / S[j] * (tau[i, j] - C[j]) for j in names))
            for i in names
        }
