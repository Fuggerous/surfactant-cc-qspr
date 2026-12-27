"""Scan-study extension (manuscript Figure 10, SI Tables S27-S29), computed from the same saved outputs as iecr_reference_benchmark.py.
1. Adds M4 (learned-difference anchor) to the scan study.
2. Fixed first scans of 5, 7, 9 and 11 points (0.4 HLD spacing, half-widths 0.8 to 2.0) for every strategy, with paired
   series-bootstrap differences against M0 (no reference) at 7 points.
3. Fully nested calibration for the strategies that need no model refit (class prior S0, constant transfer M1, class increments M2):
   for a target cluster i, the calibration residuals of every other cluster j are recomputed with cluster i removed from the
   information used to predict j (class medians and CH2/EO/PO increments from the clusters other than i and j). The ensemble-based
   strategies (M0, M3, M4, M5) would need models refitted without cluster i and are reported with the original (non-nested) widths only.
Usage: python iecr_scan_extension.py <Data_package> <out_dir>
"""
import sys, runpy, math, json, os, tempfile
from pathlib import Path
import numpy as np, pandas as pd

DP, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
here = Path(__file__).resolve().parent
tmp = tempfile.mkdtemp()
argv0 = sys.argv[:]; sys.argv = ["iecr_reference_benchmark.py", str(DP), tmp]
stdout = sys.stdout; sys.stdout = open(os.devnull, "w")
G = runpy.run_path(str(here / "iecr_reference_benchmark.py"), run_name="__main__")      # same inputs, same seed, same numbers
sys.stdout.close(); sys.stdout = stdout; sys.argv = argv0

M, Q, sel, CNT, pos_of_row = G["M"], G["Q"], G["sel"].copy(), G["CNT"], G["pos_of_row"]
conformal_q, scan_points, decision = G["conformal_q"], G["scan_points"], G["decision"]
SEED, NB = G["SEED"], G["NB"]
rng = np.random.default_rng(SEED + 7)
STRAT = {"S0": "class prior (no measurement)", "S1": "M0, gated ensemble (no measurement)", "M1": "constant transfer",
         "M2": "class increments", "M3": "residual offset", "M4": "learned-difference anchor", "M5": "blended anchor"}
GROUPS = sorted(sel.group.unique())

# ---------------- 1. calibrated scans as in the original protocol, now including M4
rows, per = [], {}
for col in STRAT:
    o = decision(sel, col); d = sel.join(o); per[col] = d
    rows.append({"strategy": col, "label": STRAT[col], "targets": len(d), "hits": int(d.hit.sum()), "retrieval": d.hit.mean(),
                 "mean_half_width": d.h.mean(), "mean_points": d.points.mean(), "winkler": d.winkler.mean(), "calibration": "original (not nested)"})

# ---------------- 2. fixed scans
fixed, T = [], {}
for col in STRAT:
    e = (sel.Cc - sel[col]).abs()
    for k in [2, 3, 4, 5]:
        h = round(0.4 * k, 1); hit = e <= h + 1e-12
        fixed.append({"strategy": col, "points": 2 * k + 1, "half_width": h, "hits": int(hit.sum()), "retrieval": float(hit.mean())})
        T[(col, 2 * k + 1)] = hit.values
FIX = pd.DataFrame(fixed)
series = sel.series.values; units = np.unique(series); idx = {u: np.where(series == u)[0] for u in units}
diff7 = []
boot_idx = [np.concatenate([idx[u] for u in rng.choice(units, len(units))]) for _ in range(NB)]
for col in ["S0", "M1", "M2", "M3", "M4", "M5"]:
    a, b = T[(col, 7)].astype(float), T[("S1", 7)].astype(float)
    bs = [a[r].mean() - b[r].mean() for r in boot_idx]
    both = int(((a == 1) & (b == 1)).sum()); only_a = int(((a == 1) & (b == 0)).sum()); only_b = int(((a == 0) & (b == 1)).sum())
    diff7.append({"strategy": col, "retrieval_7": a.mean(), "M0_retrieval_7": b.mean(), "difference": a.mean() - b.mean(),
                  "low": float(np.percentile(bs, 2.5)), "high": float(np.percentile(bs, 97.5)),
                  "gained_by_strategy": only_a, "lost_by_strategy": only_b, "both_hit": both})
DIFF = pd.DataFrame(diff7)

# ---------------- 3. fully nested calibration for S0, M1, M2
def slopes_excluding(gs):
    q = Q.copy(); q["gi"] = q["row i"].map(pos_of_row).map(M["group"]); q["gj"] = q["row j"].map(pos_of_row).map(M["group"])
    q = q[~q.gi.isin(gs) & ~q.gj.isin(gs)]; out = {}
    for kind in CNT:
        qk = q[q.kind == kind]; pooled = float(qk["observed per unit"].median()) if len(qk) else 0.0
        for cls in ["anionic", "cationic", "extended", "non_ionic"]:
            qc = qk[qk["class"] == cls]; out[(kind, cls)] = float(qc["observed per unit"].median()) if len(qc) >= 3 else pooled
    return out

def prior_excluding(t, gs):
    tr = M[~M.group.isin(gs)]; same = tr[tr["class"] == M.at[t, "class"]]
    return float((same if len(same) else tr).Cc.median())

def pred_excluding(col, row, gs):
    t, r = int(row.target), int(str(row.revealed))
    if col == "M1": return M.at[r, "Cc"]
    if col == "S0": return prior_excluding(t, gs)
    sl = slopes_excluding(gs); cls = M.at[t, "class"]
    return M.at[r, "Cc"] + sum(sl[(k, cls)] * (M.at[t, c] - M.at[r, c]) for k, c in CNT.items())

nested_rows = []
for col in ["S0", "M1", "M2"]:
    hs = {}
    for gi in GROUPS:
        res = []
        for gj in GROUPS:
            if gj == gi: continue
            for _, row in sel[sel.group == gj].iterrows():
                res.append(abs(row.Cc - pred_excluding(col, row, [gi, gj])))
        hs[gi] = conformal_q(res)
    h = sel.group.map(hs); e = (sel.Cc - sel[col]).abs(); hit = e <= h
    pts = h.map(scan_points)
    nested_rows.append({"strategy": col, "label": STRAT[col], "targets": len(sel), "hits": int(hit.sum()), "retrieval": float(hit.mean()),
                        "mean_half_width": float(h.mean()), "mean_points": float(pts.mean()),
                        "winkler": float((2 * h + 20 * np.maximum(0, e - h)).mean()), "calibration": "fully nested"})
CAL = pd.concat([pd.DataFrame(rows), pd.DataFrame(nested_rows)], ignore_index=True)

# ---------------- class coverage of the calibrated scans (original protocol), with M4
cls_rows = []
for col, d in per.items():
    c = M.loc[d.target, "class"].values
    for k in np.unique(c):
        dc = d[c == k]; cls_rows.append({"strategy": col, "class": k, "targets": len(dc), "hits": int(dc.hit.sum()), "coverage": dc.hit.mean()})
CLS = pd.DataFrame(cls_rows)

CAL.to_csv(OUT / "C_calibrated_scans_with_M4_and_nested.csv", index=False)
FIX.to_csv(OUT / "C_fixed_scans_all_strategies.csv", index=False)
DIFF.to_csv(OUT / "C_fixed7_difference_vs_M0.csv", index=False)
CLS.to_csv(OUT / "C_class_coverage_with_M4.csv", index=False)
pd.concat([pd.DataFrame({"strategy": c, "target": d.target.values, "series": d.series.values, "group": d.group.values,
                         "class": M.loc[d.target, "class"].values, "abs_e": d.abs_e.values, "h": d.h.values}) for c, d in per.items()]
          ).to_csv(OUT / "C_per_target_locked_with_M4.csv", index=False)
pd.set_option("display.width", 220)
print(CAL.round(3).to_string(index=False)); print(FIX.pivot(index="strategy", columns="points", values="retrieval").round(3))
print(FIX.pivot(index="strategy", columns="points", values="hits")); print(DIFF.round(3).to_string(index=False))
print(CLS.pivot(index="strategy", columns="class", values="coverage").round(3))

# ---------------- per-strategy 7-point retrieval with 95% series-bootstrap intervals (same bootstrap draws for every strategy)
ci7 = []
for col in STRAT:
    a = T[(col, 7)].astype(float); bs = [a[r].mean() for r in boot_idx]
    ci7.append({"strategy": col, "label": STRAT[col], "hits": int(a.sum()), "targets": len(a), "retrieval_7": a.mean(),
                "low": float(np.percentile(bs, 2.5)), "high": float(np.percentile(bs, 97.5))})
pd.DataFrame(ci7).to_csv(OUT / "C_fixed7_retrieval_ci.csv", index=False)
print(pd.DataFrame(ci7).round(3).to_string(index=False))
