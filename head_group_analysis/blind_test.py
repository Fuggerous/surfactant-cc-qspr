"""Literature blind test: predict surfactants that never entered D0-D3 with the adopted model fitted on all 165 molecules
(fixed settings, family gate, series anchor with the full-data weight 0.5), before and after one series member is known.
Input: blind_test_input.xlsx (sheet "unseen": name, SMILES, type, class_for_model, Cc, note, source) in this folder.
Usage: python blind_test.py"""
import os, sys, json, shutil, io, contextlib, numpy as np, pandas as pd
from pathlib import Path
from sklearn.linear_model import RidgeCV
H = Path(__file__).resolve().parent; R = H.parent / "data"; WORK = H / "run_blind"
WORK.mkdir(exist_ok=True)
for f in ["Cc_dataset_D3.xlsx", "design_D0.json"]: shutil.copy(R / f, WORK / f)
shutil.copytree(R / "curation", WORK / "curation", dirs_exist_ok=True)
shutil.copy(H / "blind_test_input.xlsx", WORK / "Cc_unseen_6.xlsx")      # the notebook reads this file name
os.chdir(WORK); os.environ.setdefault("CC_JOBS", "2")
import matplotlib; matplotlib.use("Agg")
nb = json.load(open(H.parent / "notebooks" / "63Case4_26d_v17_MVH8_gate_anchor_current_nested_vs_regularCV_cloud_executed.ipynb", encoding="utf-8"))
ns = {"display": lambda *a, **k: None}
for i in (1, 2, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 15, 17, 27):
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile("".join(nb["cells"][i]["source"]), f"26d_cell{i}", "exec"), ns)
X_all, y_all = ns["X_all"], np.asarray(ns["y_all"], float); NDEV = ns["N_DEV"]; EXT = ns["EXT"]; EROWS = ns["EXT_ROWS"]
FAM, SER = np.asarray(ns["FAMILY_ALL"]), np.asarray(ns["SERIES_ALL"]); MEMBERS = list(ns["MEMBERS"]); CONFIGS = ns["CONFIGS"]
ANCH = [c for c in ns["MONO"] if c in X_all.columns]
tr = np.arange(NDEV)
f = ns["TrainingSetFitter"](tr)
P = np.column_stack([f.fit_predict(m, CONFIGS[m][0], [EROWS])[0] for m in MEMBERS])
known = np.isin(FAM[EROWS], np.unique(FAM[tr])); base = np.where(known, P.mean(1), P[:, :4].mean(1))
# series anchor fitted on all 165 molecules (both orders of every same-series pair, ridge without intercept, efficient LOO over 25 alphas)
Z = X_all.iloc[tr][ANCH]; med = Z.median(); Z = Z.fillna(med).to_numpy(float); mu, sd = Z.mean(0), Z.std(0); sd[sd == 0] = 1; Z = (Z - mu) / sd
I, J = [], []
for s in np.unique(SER[tr]):
    idx = np.where(SER[tr] == s)[0]
    if len(idx) > 1:
        a, b = np.meshgrid(idx, idx); k = a != b; I += list(a[k]); J += list(b[k])
lin = RidgeCV(alphas=np.logspace(-3, 3, 25), fit_intercept=False).fit(Z[I] - Z[J], y_all[tr][I] - y_all[tr][J])
Ze = (X_all.iloc[EROWS][ANCH].fillna(med).to_numpy(float) - mu) / sd
anc = np.full(len(EROWS), np.nan); nrel = np.zeros(len(EROWS), int)
for k, i in enumerate(EROWS):
    j = np.where(SER[tr] == SER[i])[0]; nrel[k] = len(j)
    if len(j): anc[k] = np.mean(y_all[tr][j] + lin.predict(Ze[k][None, :] - Z[j]))
LAM = 0.5
pred = np.where(np.isfinite(anc), (1 - LAM) * base + LAM * anc, base)
out = EXT[["name", "class_for_model", "Cc", "family", "series key", "identical training row"]].copy()
out["family in D3"] = known; out["series relatives in D3"] = nrel; out["gated"] = base; out["anchor"] = anc; out["adopted"] = pred
out["error"] = out.Cc - out.adopted
out.to_csv(H / "blind_test_predictions.csv", index=False)
new = out[out["identical training row"].astype(str) == ""]
print(out.drop(columns=["series key"]).round(2).to_string(index=False))
for lab, m in (("all new", np.ones(len(new), bool)), ("with series relative", new["series relatives in D3"].to_numpy() > 0), ("no series relative", new["series relatives in D3"].to_numpy() == 0)):
    e = new.error.to_numpy()[m]
    if len(e): print(lab, len(e), "MAE", round(np.abs(e).mean(), 2), "RMSE", round(np.sqrt((e ** 2).mean()), 2))
