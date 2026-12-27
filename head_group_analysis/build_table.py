"""Per-molecule and per-series table for the chemistry analyses: D3 rows, descriptors, series/family, Regime B and Regime A predictions."""
import sys, numpy as np, pandas as pd
from pathlib import Path
H = Path(__file__).resolve().parent; sys.path.insert(0, str(H / "engine"))
import engine26d as E
ns = E.load(cells=(1, 2, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 15, 17, 27))
X = ns["X_all"]; y = np.asarray(ns["y_all"], float); N = ns["N"]
FAM, SER = np.asarray(ns["FAMILY_ALL"]), np.asarray(ns["SERIES_ALL"])
names = list(ns["NAME_ALL"]); rowid = list(ns["ROW_ID"])
d3 = pd.read_excel(H.parent / "data/Cc_dataset_D3.xlsx", "dataset")
cols = [c for c in X.columns if c.startswith(("S_", "H_", "cls_"))] + ["MolLogP", "MolWt", "TPSA"]
cols = [c for c in cols if c in X.columns]
T = X.iloc[:N][cols].copy(); T.insert(0, "pos", range(N)); T.insert(1, "row", rowid); T.insert(2, "name", names)
T["Cc"] = y[:N]; T["family"] = FAM[:N]; T["series"] = SER[:N]
T = T.merge(d3[["row", "SMILES", "class"]], on="row", how="left")
B = pd.read_csv(H / "inputs/regimeB_adopted_with_sim.csv"); B = B[B.arm.str.contains("adopted")]
T = T.merge(B[["pos", "group", "pred", "sim"]].rename(columns={"pred": "predB", "sim": "simB"}), on="pos", how="left")
A = pd.read_csv(H / "inputs/analysis_regimeA_predictions.csv")
Am = A.groupby("row").agg(predA=("pred", "mean"), baseA=("base", "mean"), nA=("pred", "size")).reset_index().rename(columns={"row": "pos"})
T = T.merge(Am, on="pos", how="left")
print(T.shape); print(T[["pos", "row", "name", "Cc", "predB", "predA", "family", "series", "class", "group"]].head())
print("rows of A use pos? max", A.row.max(), "N", N, "match check", np.allclose(A.groupby("row").Cc.first().values, y[A.groupby("row").Cc.first().index.values]))
T.to_csv(H / "inputs/molecules.csv", index=False)
