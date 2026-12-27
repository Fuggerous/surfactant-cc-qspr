"""Same-reference benchmark (M0-M5), locked reference rules, two references, reference noise, and the HLD scan
decision study, computed only from saved outputs of the existing analysis (no refitting, no new data).

Inputs (Data_package):
  results/one_measurement/one_measurement_predictions.csv   frozen regime B predictions with revealed references
  head_group_analysis/inputs/molecules.csv                  structure counts, class, series, cluster (index: pos)
  results/structure_insight/increment_pairs.csv             measured CH2/EO/PO pairs (index: row)
  results/leave_one_group_out_long.csv                       zero-shot regime B predictions for all 165 molecules (row)
Usage: python iecr_reference_benchmark.py <Data_package> <out_dir>
"""
import sys, json, math
from pathlib import Path
import numpy as np, pandas as pd

DP, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
SEED, NB, ALPHA, DH, CT = 2026, 2000, 0.10, 0.4, 0.06     # bootstrap seed and size, 90% intervals, scan step (HLD), cT (1/K)
rng = np.random.default_rng(SEED)

P = pd.read_csv(DP / "results/one_measurement/one_measurement_predictions.csv")
M = pd.read_csv(DP / "head_group_analysis/inputs/molecules.csv").set_index("pos")
Q = pd.read_csv(DP / "results/structure_insight/increment_pairs.csv")
L = pd.read_csv(DP / "results/leave_one_group_out_long.csv")
pos_of_row = dict(zip(M["row"], M.index))
L["pos"] = L["row"].map(pos_of_row)
ZS_ALL = L.set_index("pos")["Q2"]                       # zero-shot regime B prediction of every molecule
CNT = {"CH2": "S_tailC_total", "EO": "S_nEO", "PO": "S_nPO"}
METHODS = ["M0", "M1", "M2", "M3", "M4", "M5"]
NAMES = {"M0": "no reference (gated ensemble)", "M1": "constant transfer", "M2": "group increments",
         "M3": "residual offset", "M4": "learned-difference anchor", "M5": "blended anchor (lambda 0.5)"}


def slopes_without(group):
    """Training-cluster median increments per class (>= 3 pairs) or pooled over classes, per edit kind."""
    q = Q.copy(); q["gi"] = q["row i"].map(pos_of_row).map(M["group"]); q["gj"] = q["row j"].map(pos_of_row).map(M["group"])
    q = q[(q.gi != group) & (q.gj != group)]
    out = {}
    for kind in CNT:
        qk = q[q.kind == kind]; pooled = float(qk["observed per unit"].median()) if len(qk) else 0.0
        for cls in ["anionic", "cationic", "extended", "non_ionic"]:
            qc = qk[qk["class"] == cls]
            out[(kind, cls)] = float(qc["observed per unit"].median()) if len(qc) >= 3 else pooled
    return out


SLOPES = {g: slopes_without(g) for g in sorted(M.group.unique())}


def add_methods(df):
    """df rows: base, group, series, revealed (one or two positions), target, Cc, zero_shot, anchor, pred_lam*."""
    refs = df.revealed.astype(str).str.split(",").map(lambda v: [int(x) for x in v])
    zs = df.groupby("target").zero_shot.first().to_dict()
    m1, m2, m3 = [], [], []
    for r_list, t, g in zip(refs, df.target, df.group):
        cls = M.at[t, "class"]; sl = SLOPES[g]
        p1 = [M.at[r, "Cc"] for r in r_list]
        p2 = [M.at[r, "Cc"] + sum(sl[(k, cls)] * (M.at[t, c] - M.at[r, c]) for k, c in CNT.items()) for r in r_list]
        p3 = [zs[t] + (M.at[r, "Cc"] - zs.get(r, ZS_ALL[r])) for r in r_list]
        m1.append(np.mean(p1)); m2.append(np.mean(p2)); m3.append(np.mean(p3))
    df = df.assign(M0=df.zero_shot, M1=m1, M2=m2, M3=m3, M4=df.anchor, M5=df["pred_lam0.5"])
    for m in METHODS:
        df["ae_" + m] = (df.Cc - df[m]).abs(); df["se_" + m] = (df.Cc - df[m]) ** 2
    return df


def target_table(df):
    """Average absolute and squared errors over the references of each target (as in the published one-measurement test)."""
    agg = {c: "mean" for c in df.columns if c.startswith(("ae_", "se_"))}
    agg.update(group="first", series="first", Cc="first")
    return df.groupby("target").agg(agg)


def summarize(T):
    row = {"targets": len(T), "series": T.series.nunique(), "clusters": T.group.nunique()}
    for m in METHODS:
        row["MAE_" + m] = T["ae_" + m].mean(); row["RMSE_" + m] = math.sqrt(T["se_" + m].mean())
    return row


def boot_diff(T, a, b, unit):
    """Bootstrap (by series or cluster) of MAE(a) - MAE(b), target-weighted; returns estimate and 95% interval."""
    units = T[unit].unique(); idx = {u: T.index[T[unit] == u] for u in units}
    est = T["ae_" + a].mean() - T["ae_" + b].mean(); bs = []
    for _ in range(NB):
        pick = rng.choice(units, len(units)); rows = np.concatenate([idx[u] for u in pick])
        sub = T.loc[rows]; bs.append(sub["ae_" + a].mean() - sub["ae_" + b].mean())
    return est, float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def wins(T, a, b, unit):
    g = T.groupby(unit)[["ae_" + a, "ae_" + b]].mean()
    return int((g["ae_" + a] < g["ae_" + b]).sum()), len(g)


def reference_rule(rule):
    """One reference per multi-member series, chosen from structures only (tail-carbon count; ties by SMILES)."""
    pick = {}
    for s, grp in M[M.series.isin(P.series.unique())].groupby("series"):
        grp = grp.assign(_s=grp.SMILES.astype(str)).sort_values(["S_tailC_total", "_s"])
        if len(grp) < 2: continue
        k = {"middle": (len(grp) - 1) // 2, "shortest": 0, "longest": len(grp) - 1}[rule]
        pick[s] = int(grp.index[k])
    return pick


results = {}
for base in P.base.unique():
    one = add_methods(P[(P.base == base) & (P.k == 1)].reset_index(drop=True))
    T = target_table(one); key = base.split(" (")[0]
    res = {"rotating": summarize(T)}
    for a, b in [("M5", "M3"), ("M5", "M1"), ("M5", "M2"), ("M5", "M4"), ("M3", "M1"), ("M5", "M0"), ("M3", "M0")]:
        res[f"{a}-{b}"] = {"series": boot_diff(T, a, b, "series"), "cluster": boot_diff(T, a, b, "group"),
                           "series_wins": wins(T, a, b, "series"), "cluster_wins": wins(T, a, b, "group")}
    per_cluster = T.groupby("group").agg(targets=("Cc", "size"), series=("series", "nunique"),
                                         **{f"MAE_{m}": ("ae_" + m, "mean") for m in METHODS})
    per_cluster.to_csv(OUT / f"A_per_cluster_{key.replace(' ', '_')}.csv")
    T.to_csv(OUT / f"A_per_target_{key.replace(' ', '_')}.csv")
    # locked reference rules
    for rule in ["middle", "shortest", "longest"]:
        pick = reference_rule(rule)
        sel = one[[pick.get(s) == int(str(r)) for s, r in zip(one.series, one.revealed)]]
        Tr = target_table(sel); r_ = summarize(Tr)
        r_["M5-M3"] = {"series": boot_diff(Tr, "M5", "M3", "series"), "cluster": boot_diff(Tr, "M5", "M3", "group"),
                       "series_wins": wins(Tr, "M5", "M3", "series")}
        r_["M5-M1"] = {"series": boot_diff(Tr, "M5", "M1", "series"), "series_wins": wins(Tr, "M5", "M1", "series")}
        r_["M3-M0"] = {"series": boot_diff(Tr, "M3", "M0", "series")}
        r_["M5-M2"] = {"series": boot_diff(Tr, "M5", "M2", "series"), "cluster": boot_diff(Tr, "M5", "M2", "group"), "series_wins": wins(Tr, "M5", "M2", "series")}
        r_["M2-M3"] = {"series": boot_diff(Tr, "M2", "M3", "series"), "series_wins": wins(Tr, "M2", "M3", "series")}
        res["rule_" + rule] = r_
        if key.startswith("analysis") and rule == "middle":
            Tr.to_csv(OUT / "A_per_target_rule_middle.csv"); pd.Series(pick).to_csv(OUT / "A_reference_rule_middle.csv")
    # two references versus one on the same targets
    two = add_methods(P[(P.base == base) & (P.k == 2)].reset_index(drop=True)); T2 = target_table(two)
    T1 = T.loc[T2.index]
    res["k1_on_k2_targets"] = summarize(T1); res["k2"] = summarize(T2)
    # reference noise: perturb the revealed Cc by N(0, sd^2); each method shifts by a known multiple of the perturbation
    shift = {"M0": 0.0, "M1": 1.0, "M2": 1.0, "M3": 1.0, "M4": 1.0, "M5": 0.5}
    noise = {}
    for sd in [0.1, 0.27, 0.5]:
        acc = {m: [] for m in METHODS}
        for _ in range(200):
            d = rng.normal(0, sd, len(one))
            for m in METHODS:
                e = (one.Cc - (one[m] + shift[m] * d)).abs()
                acc[m].append(e.groupby(one.target).mean().mean())
        noise[sd] = {m: float(np.mean(v)) for m, v in acc.items()}
    res["noise"] = noise
    results[key] = res

# ---------------- HLD scan decision study (regime B, analysis design, locked middle-homolog reference)
one = add_methods(P[(P.base.str.startswith("analysis")) & (P.k == 1)].reset_index(drop=True))
pick = reference_rule("middle")
sel = one[[pick.get(s) == int(str(r)) for s, r in zip(one.series, one.revealed)]].copy()
# class-prior centre: median Cc of the same class in the training clusters (overall training median if the class is absent)
def class_prior(t, g):
    tr = M[M.group != g]; same = tr[tr["class"] == M.at[t, "class"]]
    return float((same if len(same) else tr).Cc.median())
ALLB = pd.DataFrame({"target": M.index, "group": M.group, "class": M["class"], "Cc": M.Cc,
                     "S0": [class_prior(t, g) for t, g in zip(M.index, M.group)], "S1": ZS_ALL.reindex(M.index).values})
sel["S0"] = [class_prior(t, g) for t, g in zip(sel.target, sel.group)]; sel["S1"] = sel.M0
STRAT = {"S0": "class prior, no model", "S1": "no-reference QSPR (M0)", "M1": "constant transfer", "M2": "group increments",
         "M3": "residual offset", "M5": "blended anchor"}


def conformal_q(abs_res, a=ALPHA):
    v = np.sort(np.asarray(abs_res)); n = len(v); k = min(n, math.ceil((n + 1) * (1 - a))); return float(v[k - 1])


def scan_points(h):
    return 2 * math.ceil(h / DH - 1e-9) + 1


def decision(df, col):
    e = (df.Cc - df[col]).abs(); out = []
    for g in sorted(df.group.unique()):
        h = conformal_q(e[df.group != g])                    # cross-conformal: width from the other clusters
        for i in df.index[df.group == g]:
            out.append((i, h, e[i]))
    o = pd.DataFrame(out, columns=["i", "h", "abs_e"]).set_index("i")
    o["hit"] = o.abs_e <= o.h; o["points"] = o.h.map(scan_points)
    o["winkler"] = 2 * o.h + (2 / ALPHA) * np.maximum(0, o.abs_e - o.h)
    return o


rows, cls_rows, budget, PT = [], [], [], []
for name, df in [("non-reference targets, middle-homolog reference", sel), ("all 165 molecules, no reference", ALLB)]:
    cols = list(STRAT) if "middle" in name else ["S0", "S1"]
    for col in cols:
        o = decision(df, col); d = df.join(o)
        if "middle" in name:
            PT.append(pd.DataFrame({"strategy": col, "target": d["target"].values, "series": d["series"].values, "group": d["group"].values,
                                    "class": M.loc[d["target"], "class"].values, "abs_e": d.abs_e.values, "h": d.h.values}))
        miss = d[~d.hit]
        rows.append({"set": name, "strategy": col, "label": STRAT[col], "targets": len(d), "retrieval": d.hit.mean(),
                     "mean_half_width": d.h.mean(), "mean_points": d.points.mean(), "winkler": d.winkler.mean(),
                     "misses": int((~d.hit).sum()), "mean_overshoot_of_misses": float((miss.abs_e - miss.h).mean()) if len(miss) else 0.0,
                     "within_0.2_at_centre": float((d.abs_e <= 0.2).mean())})
        cls = M.loc[d.target if "target" in d else d.index, "class"].values if "middle" in name else d["class"].values
        for c in np.unique(cls):
            dc = d[cls == c]; cls_rows.append({"set": name, "strategy": col, "class": c, "targets": len(dc), "coverage": dc.hit.mean(), "mean_half_width": dc.h.mean()})
        for k in [2, 3, 4, 5]:                                # (2k + 1) points at 0.4 spacing span +-0.4k
            h = round(0.4 * k, 1)
            budget.append({"set": name, "strategy": col, "half_width": h, "points": 2 * k + 1, "retrieval": float((d.abs_e <= h + 1e-12).mean())})
for name, df in [("all 165 molecules, no reference", ALLB), ("non-reference targets, middle-homolog reference", sel)]:
    for col in ["S0", "S1"]:
        e = (df.Cc - df[col]).abs(); results[f"MAE {col} on {name}"] = [float(e.mean()), float(np.sqrt((e ** 2).mean())), int(len(e))]
DEC = pd.DataFrame(rows); DEC.to_csv(OUT / "B_decision_summary.csv", index=False)
CLS = pd.DataFrame(cls_rows); CLS.to_csv(OUT / "B_coverage_by_class.csv", index=False)
BUD = pd.DataFrame(budget); BUD.to_csv(OUT / "B_retrieval_at_fixed_scan.csv", index=False)
# bootstrap by series: retrieval difference M5 - S1 at the fixed 7-point scan (half-width 1.0)
d = sel.copy(); d["hit5"] = (d.Cc - d.M5).abs() <= 1.2 + 1e-12; d["hit1"] = (d.Cc - d.M0).abs() <= 1.2 + 1e-12   # 7 points at 0.4 spacing
T = d.groupby("target").agg(series=("series", "first"), h5=("hit5", "mean"), h1=("hit1", "mean"))
units = T.series.unique(); idx = {u: T.index[T.series == u] for u in units}; bs = []
for _ in range(NB):
    pick_ = rng.choice(units, len(units)); r_ = np.concatenate([idx[u] for u in pick_]); bs.append(T.loc[r_].h5.mean() - T.loc[r_].h1.mean())
results["B_retrieval_diff_M5_minus_M0_7_points"] = [float(T.h5.mean() - T.h1.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
results["slopes"] = {str(g): {f"{k}|{c}": v for (k, c), v in s.items()} for g, s in SLOPES.items()}
results["decision_constants"] = {"scan_step_HLD": DH, "cT": CT, "alpha": ALPHA, "seed": SEED, "bootstrap": NB}
json.dump(results, open(OUT / "results_iecr_benchmark.json", "w"), indent=1, default=lambda o: list(o) if isinstance(o, tuple) else str(o))
pd.set_option("display.width", 200)
for k, r in results.items():
    if isinstance(r, dict) and "rotating" in r:
        print("=====", k)
        for kk in ["rotating", "rule_middle", "rule_shortest", "rule_longest", "k1_on_k2_targets", "k2"]:
            x = r[kk]; print(f"{kk:18s} n={x['targets']}/{x['series']}/{x['clusters']} " + " ".join(f"{m}:{x['MAE_'+m]:.3f}/{x['RMSE_'+m]:.3f}" for m in METHODS))
        for kk in ["M5-M3", "M5-M1", "M5-M2", "M5-M4", "M3-M1", "M5-M0", "M3-M0"]:
            x = r[kk]; print(kk, "series", np.round(x["series"], 3), "cluster", np.round(x["cluster"], 3), "wins s", x["series_wins"], "c", x["cluster_wins"])
        for rule in ["rule_middle", "rule_shortest", "rule_longest"]:
            print(rule, "M5-M2", np.round(r[rule]["M5-M2"]["series"], 3), r[rule]["M5-M2"]["series_wins"], "M2-M3", np.round(r[rule]["M2-M3"]["series"], 3))
            print(rule, "M5-M3", np.round(r[rule]["M5-M3"]["series"], 3), r[rule]["M5-M3"]["series_wins"], "M5-M1", np.round(r[rule]["M5-M1"]["series"], 3), "M3-M0", np.round(r[rule]["M3-M0"]["series"], 3))
        print("noise", {sd: {m: round(v, 3) for m, v in d_.items()} for sd, d_ in r["noise"].items()})
print(DEC.round(3).to_string(index=False)); print(BUD.round(3).to_string(index=False)); print(CLS.round(3).to_string(index=False))
print({k: v for k, v in results.items() if k.startswith("MAE S")})
print("B diff", np.round(results["B_retrieval_diff_M5_minus_M0_7_points"], 3))

# ---------------- figure inputs (separate generator, so the numbers above are unchanged)
pd.concat(PT).to_csv(OUT / "B_per_target_locked.csv", index=False)
rng2 = np.random.default_rng(SEED + 1); ci_rows = []
for label, fname in [("rotating", "A_per_target_analysis_design.csv"), ("locked middle", "A_per_target_rule_middle.csv")]:
    T = pd.read_csv(OUT / fname); units = T.series.unique(); idx = {u: np.where(T.series.values == u)[0] for u in units}
    bs = {m: [] for m in METHODS}
    for _ in range(NB):
        rows_ = np.concatenate([idx[u] for u in rng2.choice(units, len(units))])
        for m in METHODS: bs[m].append(T["ae_" + m].values[rows_].mean())
    for m in METHODS:
        ci_rows.append({"design": label, "method": m, "MAE": T["ae_" + m].mean(), "low": np.percentile(bs[m], 2.5), "high": np.percentile(bs[m], 97.5)})
pd.DataFrame(ci_rows).to_csv(OUT / "A_mae_series_ci.csv", index=False)
