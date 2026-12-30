"""Rebuild cp_processed.json from the heat capacity CSV files in data/raw.

Run this after editing a CSV:  python cp_processed.py
"""
import csv
import json
import os

import numpy as np

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLE_PATH = os.path.join(BASE_DIR, "raw", "cp_table_raw.csv")
SHOMATE_PATH = os.path.join(BASE_DIR, "raw", "cp_shomate_raw.csv")
OUTPUT_PATH = os.path.join(BASE_DIR, "processed", "cp_processed.json")

SHOMATE_KEYS = ("A", "B", "C", "D", "E", "F", "G", "H", "Tmin", "Tmax")


def _read(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        return [row for row in csv.DictReader(f) if row["Component"].strip()]


def build():
    output = {}

    for row in _read(TABLE_PATH):
        comp = output.setdefault(row["Component"].strip(), {})
        comp.setdefault("table", []).append(
            {"T": float(row["T"]), "Cp": float(row["Cp"]), "Units": row["Units"].strip()}
        )

    for comp in output.values():
        table = sorted(comp["table"], key=lambda r: r["T"])
        coeffs = np.polyfit([r["T"] for r in table], [r["Cp"] for r in table], 3)
        comp["table"] = table
        comp["poly"] = {"order": 3, "coeffs": coeffs.tolist(), "units": table[0]["Units"]}

    # A compound can have several Shomate ranges, and can also have a table.
    for row in _read(SHOMATE_PATH):
        comp = output.setdefault(row["Component"].strip(), {})
        entry = {key: float(row[key]) for key in SHOMATE_KEYS}
        entry["units"] = row["Units"].strip()
        comp.setdefault("shomate", []).append(entry)

    return output


if __name__ == "__main__":
    with open(OUTPUT_PATH, "w") as f:
        json.dump(build(), f, indent=4)
    print("Wrote:", OUTPUT_PATH)
