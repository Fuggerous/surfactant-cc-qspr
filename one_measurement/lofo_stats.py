"""Leave-one-family-out test (families with at least three molecules; manuscript Section 3.4 and SI Table S9):
uncertainty over molecules, families and hierarchically (B = 4000, seed 7) and an exact sign-flip test over the 13 families.

Usage (from the repository root):  python one_measurement/lofo_stats.py . <out_dir>
Inputs, all in this repository: head_group_analysis/inputs/molecules.csv (reported Cc and head-group family of the 165 molecules)
and results/imposed_increments/family_out_predictions.csv (family-out predictions of the adopted model, Q0, and of the
imposed-increment model, Q5). Outputs: lofo_uncertainty.csv and lofo_per_family.csv (as in results/one_measurement/).
The original run read the reported Cc and families from a pickled state of notebook 26d; this version reads the same values
from molecules.csv and reproduces the deposited files (checked before deposit)."""
import sys
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

ROOT, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
mol = pd.read_csv(ROOT / "head_group_analysis/inputs/molecules.csv").sort_values("pos").reset_index(drop=True)
d = pd.read_csv(ROOT / "results/imposed_increments/family_out_predictions.csv")
N = len(mol); Y = mol.Cc.to_numpy(float); FAM = mol.family.to_numpy()
assert np.allclose(Y[d.pos], d.Cc) and (FAM[d.pos] == d.family).all()
y = d.Cc.to_numpy(); F = d.family.to_numpy(); G = np.unique(F); gidx = {g: np.where(F == g)[0] for g in G}; nG = len(G); B = 4000
arms = {"adopted": d.Q0.to_numpy(), "imposed increments (Q5)": d.Q5.to_numpy(),
        "training mean": np.array([Y[FAM != f].mean() for f in F])}
E = {k: (y - v) ** 2 for k, v in arms.items()}
rmse = lambda e: float(np.sqrt(np.mean(e)))


def boots(stat, kind, seed=7):
    rng = np.random.default_rng(seed); out = np.empty(B)
    for i in range(B):
        if kind == "molecule":
            pick = rng.integers(0, len(y), len(y))
        elif kind == "family":
            pick = np.concatenate([gidx[g] for g in rng.choice(G, nG)])
        else:
            pick = np.concatenate([rng.choice(gidx[g], len(gidx[g])) for g in rng.choice(G, nG)])
        out[i] = stat(pick)
    return out


rows = []
e = E["adopted"]
rec = {"result": "RMSE, adopted model", "value": rmse(e)}
for k in ("molecule", "family", "hierarchical"):
    rec[f"low {k}"], rec[f"high {k}"] = np.percentile(boots(lambda p: rmse(e[p]), k), [2.5, 97.5])
rows.append(rec)
r2 = lambda p: 1 - e[p].sum() / ((y[p] - y[p].mean()) ** 2).sum()
rec = {"result": "R2, adopted model", "value": r2(np.arange(len(y)))}
for k in ("molecule", "family", "hierarchical"):
    rec[f"low {k}"], rec[f"high {k}"] = np.percentile(boots(r2, k), [2.5, 97.5])
rows.append(rec)
signs = np.array(list(product([1, -1], repeat=nG)))
for lab, a, b in (("Imposed increments (Q5) - adopted model", "adopted", "imposed increments (Q5)"),
                  ("Adopted model - training mean", "training mean", "adopted")):
    Ea, Eb = E[a], E[b]; rec = {"result": lab, "value": rmse(Eb) - rmse(Ea)}
    for k in ("molecule", "family", "hierarchical"):
        rec[f"low {k}"], rec[f"high {k}"] = np.percentile(boots(lambda p: rmse(Eb[p]) - rmse(Ea[p]), k), [2.5, 97.5])
    dg = np.array([rmse(Eb[gidx[g]]) - rmse(Ea[gidx[g]]) for g in G])
    rec["families higher / lower"] = f"{int((dg > 0).sum())} / {int((dg < 0).sum())}"
    dm = np.array([Eb[gidx[g]].mean() - Ea[gidx[g]].mean() for g in G]); w = np.array([len(gidx[g]) for g in G])
    rec["sign-flip p"] = float(np.mean(np.abs((signs * (w * dm)).sum(1)) >= abs((w * dm).sum()) - 1e-12))
    rows.append(rec)
R = pd.DataFrame(rows); R.to_csv(OUT / "lofo_uncertainty.csv", index=False)
PF = pd.DataFrame([{"family": g, "molecules": len(gidx[g]), "RMSE adopted": rmse(E["adopted"][gidx[g]]),
                    "RMSE training mean": rmse(E["training mean"][gidx[g]]), "RMSE Q5": rmse(E["imposed increments (Q5)"][gidx[g]])} for g in G])
PF = PF.sort_values("molecules", ascending=False); PF.to_csv(OUT / "lofo_per_family.csv", index=False)
pd.set_option("display.width", 250); print(R.round(3).to_string(index=False)); print(PF.round(2).to_string(index=False))
