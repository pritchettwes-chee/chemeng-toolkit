"""Rebuild antoine_processed.json from data/raw/antoine_raw.csv.

Run this after editing the CSV:  python antoine_processed.py
"""
import csv
import json
import os

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANT_PATH = os.path.join(BASE_DIR, "raw", "antoine_raw.csv")
OUT_PATH = os.path.join(BASE_DIR, "processed", "antoine_processed.json")


def build():
    antoine_dict = {}
    with open(ANT_PATH, "r", encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            entry = {key: float(row[key]) for key in ("A", "B", "C", "Tmin", "Tmax")}
            entry["Tunit"] = row["Tunit"].strip()
            entry["Punit"] = row["Punit"].strip()
            entry["Source"] = row["Source"].strip()
            antoine_dict.setdefault(row["Component"].strip(), []).append(entry)
    return antoine_dict


if __name__ == "__main__":
    with open(OUT_PATH, "w") as f:
        json.dump(build(), f, indent=4)
    print("Wrote:", OUT_PATH)
