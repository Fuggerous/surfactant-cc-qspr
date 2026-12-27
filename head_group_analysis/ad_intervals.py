"""B5: which measure flags large errors (|error| > 1 Cc unit): leverage, similarity, series coverage (ROC AUC).
B6: 90% intervals after one measured series member (cluster-wise cross-conformal), against the same targets without calibration."""
import json, numpy as np, pandas as pd
from pathlib import Path
from sklearn.metrics import roc_auc_score
H = Path(__file__).resolve().parent; ROOT = H.parent; IN, OUT = H / "inputs", H / "outputs"; OUT.mkdir(exist_ok=True); AU = IN
rng = np.random.default_rng(11); NB = 2000; R = {}
T = pd.read_csv(IN / "molecules.csv"); SER = T.series.to_numpy()
# ---- per-prediction series coverage for the analysis design (a member of the same series in that training set)
D = json.load(open(ROOT / "data/design_D0.json")); pos = {int(r): i for i, r in enumerate(T.row)}
mp = lambda ids: np.array(sorted(pos[int(i)] for i in ids if int(i) in pos), int)
cov = {}
for r in D["outer"]:
    for f, (tr0, te0) in enumerate(D["outer"][r]):
        tr = set(SER[mp(tr0)])
        for j in mp(te0): cov[(int(r), f, int(j))] = SER[j] in tr
A = pd.read_csv(AU / "regimeA_with_sim.csv"); A["covered"] = [cov[(r, s, p)] for r, s, p in zip(A.repeat, A.split, A.row)]
Ad = A[A.repeat < 5].copy(); Ad["regime"] = "A"
B = pd.read_csv(AU / "regimeB_adopted_with_sim.csv"); B = B[B.arm.str.contains("adopted")].copy(); B["covered"] = False; B["regime"] = "B"
S = pd.concat([Ad[["regime", "e", "sim", "covered"]], B[["regime", "e", "sim", "covered"]]])
S["big"] = S.e.abs() > 1
AD = pd.read_csv(ROOT / "results/publication_analysis/applicability_domain_points.csv"); AD["big"] = AD["abs error"] > 1
AD["regime"] = np.where(AD.set == "coverage test", "A", "B")
def auc(yb, score):
    a = roc_auc_score(yb, score); b = []
    yb, score = np.asarray(yb), np.asarray(score)
    for _ in range(NB):
        k = rng.integers(0, len(yb), len(yb))
        if yb[k].min() != yb[k].max(): b.append(roc_auc_score(yb[k], score[k]))
    return dict(AUC=float(a), CI=[float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))], n=int(len(yb)), large=int(np.sum(yb)))
for lab, sub_s, sub_ad in (("pooled", S, AD), ("A", S[S.regime == "A"], AD[AD.regime == "A"]), ("B", S[S.regime == "B"], AD[AD.regime == "B"])):
    R[f"AUC_{lab}"] = {"leverage": auc(sub_ad.big, sub_ad["h/h*"]), "dissimilarity": auc(sub_s.big, -sub_s.sim)}
    if lab == "pooled": R[f"AUC_{lab}"]["no series relative"] = auc(sub_s.big, ~sub_s.covered)
R["large_error_rate"] = {"A_covered": float(S[(S.regime == "A") & S.covered].big.mean()), "A_not_covered": float(S[(S.regime == "A") & ~S.covered].big.mean()) if (~S[S.regime == "A"].covered).any() else None,
                         "B": float(S[S.regime == "B"].big.mean()), "n_A_not_covered": int((~S[S.regime == "A"].covered).sum())}
# ---- B6: one measured member, analysis design, lambda 0.5
O = pd.read_csv(ROOT / "results/one_measurement/one_measurement_predictions.csv")
O = O[(O.base.str.startswith("analysis")) & (O.k == 1)].copy()
O["e_cal"] = O.Cc - O["pred_lam0.5"]; O["e_zero"] = O.Cc - O.zero_shot
def q90(abs_e, w=None):
    a = np.asarray(abs_e, float); w = np.ones_like(a) if w is None else np.asarray(w, float)
    o = np.argsort(a); a, w = a[o], w[o]; cw = np.cumsum(w) / (w.sum() + w.mean())   # weighted conformal quantile with the (n+1) correction
    k = np.searchsorted(cw, 0.90); return float(a[min(k, len(a) - 1)])
O["w"] = 1.0 / O.groupby("target").target.transform("size")
Z = O.groupby("target").agg(e_zero=("e_zero", "first"), group=("group", "first")).reset_index()
rows = []
for g in sorted(O.group.unique()):
    cal, te = O[O.group != g], O[O.group == g]
    qc = q90(cal.e_cal.abs(), cal.w); qz = q90(Z[Z.group != g].e_zero.abs())
    for t, tt in te.groupby("target"):
        rows.append(dict(group=g, target=t, q_cal=qc, q_zero=qz, cov_cal=float((tt.e_cal.abs() <= qc).mean()), cov_zero=float(abs(tt.e_zero.iloc[0]) <= qz)))
C = pd.DataFrame(rows)
R["intervals_one_member"] = dict(targets=int(len(C)), halfwidth_cal_mean=float(C.groupby("group").q_cal.first().mean()), halfwidth_zero_mean=float(C.groupby("group").q_zero.first().mean()),
                                  halfwidth_cal_range=[float(C.q_cal.min()), float(C.q_cal.max())], halfwidth_zero_range=[float(C.q_zero.min()), float(C.q_zero.max())],
                                  coverage_cal=float(C.cov_cal.mean()), coverage_zero=float(C.cov_zero.mean()),
                                  pooled_q_cal=q90(O.e_cal.abs(), O.w), pooled_q_zero=q90(Z.e_zero.abs()))
R["intervals_by_cluster"] = C.groupby("group").agg(q_cal=("q_cal", "first"), q_zero=("q_zero", "first"), cov_cal=("cov_cal", "mean"), cov_zero=("cov_zero", "mean"), targets=("target", "size")).round(3).reset_index().to_dict("records")
json.dump(R, open(OUT / "results_ad_int.json", "w"), indent=1)
print(json.dumps(R, indent=1)[:4000])
