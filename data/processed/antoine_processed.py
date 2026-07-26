import csv
import json
import os

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANT_PATH = os.path.join(BASE_DIR, "raw", "antoine_raw.csv")
OUT_PATH = os.path.join(BASE_DIR, "processed", "antoine_processed.json")

antoine_dict = {}

with open(ANT_PATH, "r", encoding="utf-8-sig") as f:
    reader = csv.DictReader(f)

    for row in reader:
        row = {k.strip(): v.strip() for k, v in row.items()}
        comp = row["Component"]
        entry = {
            "A": float(row["A"]),
            "B": float(row["B"]),
            "C": float(row["C"]),
            "Tmin": float(row["Tmin"]),
            "Tmax": float(row["Tmax"]),
            "Tunit": row["Tunit"],
            "Punit": row["Punit"],
        }

        if comp not in antoine_dict:
            antoine_dict[comp] = []

        antoine_dict[comp].append(entry)

with open(OUT_PATH, "w") as f:
    json.dump(antoine_dict, f, indent=4)

print("Wrote:", OUT_PATH)




