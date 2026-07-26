import pandas as pd
import numpy as np
import json
import os

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TABLE_PATH = os.path.join(BASE_DIR, "raw","cp_table_raw.csv")
SHOMATE_PATH = os.path.join(BASE_DIR, "raw","cp_shomate_raw.csv")

table_df = pd.read_csv(TABLE_PATH)
shomate_df = pd.read_csv(SHOMATE_PATH)

output = {}
for comp, group in table_df.groupby("Component"):
    T = group["T"].values.astype(float)
    Cp = group["Cp"].values.astype(float)
    units = group["Units"].iloc[0]

    coeffs = np.polyfit(T, Cp, 3)
    if comp not in output:
        output[comp] = {}

    poly_dict = {
        "order": 3,
        "coeffs": coeffs.tolist(),
        "units": units,
    }

    table_list = group[["T","Cp","Units"]].to_dict(orient="records")

    output[comp] = {
        "poly": poly_dict,
        "table": table_list,
    }
for comp, group in shomate_df.groupby("Component"):
    row = group.iloc[0]
    if comp not in output:
        output[comp] = {}
    output.setdefault(comp, {})
    output[comp] = {
        "shomate":{
            "A": float(row["A"]),
            "B": float(row["B"]),
            "C": float(row["C"]),
            "D": float(row["D"]),
            "E": float(row["E"]),
            "F": float(row["F"]),
            "G": float(row["G"]),
            "H": float(row["H"]),
            "Tmin": float(row["Tmin"]),
            "Tmax": float(row["Tmax"]),
            "units": row["Units"],
        }
    }

OUTPUT_PATH = os.path.join(BASE_DIR, "processed", "cp_processed.json")
with open(OUTPUT_PATH, "w") as f:
    json.dump(output, f, indent=4)



