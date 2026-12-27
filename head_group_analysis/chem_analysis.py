"""Head-group analyses of manuscript Section 2.5.7 and SI Tables S19-S21 (no new measurements).
A. Additive head-group model: Cc = head-group term (family) + class-specific tail-carbon slope + EO slope (nonionic / ionic) + PO slope
   + tail-shape terms. Fitted in the same training sets as the ensemble (analysis design, regime A) and with whole clusters held out
   (regime B). Head-group terms from the full data with series-bootstrap intervals.
B. Series level for new head groups: predicted against measured series means (shrinkage slope) for the ensemble and the additive model;
   correlation of the two models' series offsets; share of the offset explained by the head-group term.
C. Head dependence of measured increments (CH2, EO) from the measured pairs of Table S5.
Writes results.json and CSV tables in this folder."""
import json, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, kruskal
H = Path(__file__).resolve().parent; ROOT = H.parent; IN, OUT = H / "inputs", H / "outputs"; OUT.mkdir(exist_ok=True)
rng = np.random.default_rng(7); NB = 2000
T = pd.read_csv(IN / "molecules.csv"); N = len(T)
T["cls"] = T["class"].map({"non_ionic": "nonionic"}).fillna(T["class"])
y = T.Cc.to_numpy(float)
FAM = T.family.to_numpy(); CLS = T.cls.to_numpy(); SER = T.series.to_numpy(); GRP = T.group.to_numpy()
C = T.S_tailC_total.to_numpy(float); EO = T.S_nEO.to_numpy(float); PO = T.S_nPO.to_numpy(float)
SHAPE = np.zeros((N, 0))   # tail-shape terms left out: they are collinear with single families (aryl, twin-tail heads) and extrapolate badly
CLASSES = ["anionic", "cationic", "extended", "nonionic"]
REFC = 12.0
R = {}


def design(idx, fams):
    """columns: family dummies (head terms), C x class, EO x {nonionic, ionic}, PO, tail-shape terms"""
    X = [(FAM[idx] == f).astype(float) for f in fams]
    X += [C[idx] * (CLS[idx] == c) for c in CLASSES]
    X += [EO[idx] * (CLS[idx] == "nonionic"), EO[idx] * (CLS[idx] != "nonionic"), PO[idx]]
    return np.column_stack(X + [SHAPE[idx]])


def fit(tr, alpha=1e-3):
    fams = sorted(set(FAM[tr]))
    X = design(tr, fams); A = X.T @ X + alpha * np.eye(X.shape[1])
    b = np.linalg.solve(A, X.T @ y[tr])
    return dict(fams=fams, b=b, head={f: b[k] for k, f in enumerate(fams)}, tr=tr)


def predict(m, idx):
    fams = m["fams"]; k = len(fams)
    X = design(idx, fams)
    out = X @ m["b"]
    # head term for a family absent from training: molecule-weighted mean of the training head terms of the same class
    tr = m["tr"]
    for i, j in enumerate(idx):
        if FAM[j] not in m["head"]:
            same = [FAM[t] for t in tr if CLS[t] == CLS[j]]
            pool = same if same else list(FAM[tr])
            out[i] += np.mean([m["head"][f] for f in pool])
    return out


def mets(e):
    e = np.asarray(e); return dict(n=int(len(e)), MAE=float(np.mean(np.abs(e))), RMSE=float(np.sqrt(np.mean(e ** 2))))


def r2(yt, yp):
    return float(1 - np.sum((yt - yp) ** 2) / np.sum((yt - yt.mean()) ** 2))


# ---------------- A1. regime A, analysis design (same outer splits as Table 5)
D = json.load(open(ROOT / "data/design_D0.json")); pos = {int(r): i for i, r in enumerate(T.row)}
mp = lambda ids: np.array(sorted(pos[int(i)] for i in ids if int(i) in pos), int)
rowsA = []
for r in sorted(D["outer"], key=int):
    for f, (tr0, te0) in enumerate(D["outer"][r]):
        tr, te = mp(tr0), mp(te0); m = fit(tr)
        rowsA.append(pd.DataFrame(dict(repeat=int(r), split=f, pos=te, Cc=y[te], add=predict(m, te))))
A = pd.concat(rowsA)
ens = pd.read_csv(IN / "analysis_regimeA_predictions.csv").rename(columns={"row": "pos"})
A = A.merge(ens[["repeat", "split", "pos", "pred"]], on=["repeat", "split", "pos"], how="left")
for nm, msk in (("dev", A.repeat < 5), ("conf", A.repeat >= 5)):
    a = A[msk]
    R[f"A_{nm}_additive"] = {**mets(a.Cc - a["add"]), "R2": r2(a.Cc.values, a["add"].values)}
    R[f"A_{nm}_ensemble"] = {**mets(a.Cc - a.pred), "R2": r2(a.Cc.values, a.pred.values)}
A.to_csv(OUT / "additive_regimeA_predictions.csv", index=False)

# ---------------- A2. regime B, leave one cluster out
rowsB = []
for g in sorted(set(GRP)):
    tr = np.where(GRP != g)[0]; te = np.where(GRP == g)[0]; m = fit(tr)
    rowsB.append(pd.DataFrame(dict(group=g, pos=te, Cc=y[te], add=predict(m, te), ens=T.predB.to_numpy()[te])))
B = pd.concat(rowsB).sort_values("pos").reset_index(drop=True)
R["B_additive"] = {**mets(B.Cc - B["add"]), "R2": r2(B.Cc.values, B["add"].values)}
R["B_ensemble"] = {**mets(B.Cc - B.ens), "R2": r2(B.Cc.values, B.ens.values)}
# per-cluster comparison
pc = B.assign(ea=(B.Cc - B["add"]).abs(), ee=(B.Cc - B.ens).abs()).groupby("group")[["ea", "ee"]].mean()
R["B_clusters_additive_better"] = int((pc.ea < pc.ee).sum())
B.to_csv(OUT / "additive_regimeB_predictions.csv", index=False)

# ---------------- A3. series offsets: ensemble vs additive (multi-member series, molecule-weighted as in Table S9)
B["series"] = SER[B.pos]; B["n"] = B.groupby("series").Cc.transform("size")
M = B[B.n > 1].copy()
for k in ("ens", "add"):
    M[f"off_{k}"] = M.groupby("series")[k].transform(lambda s: 0) + (M.Cc - M[k]).groupby(M.series).transform("mean")
    M[f"res_{k}"] = (M.Cc - M[k]) - M[f"off_{k}"]
R["offset_ens"] = dict(RMS=float(np.sqrt((M.off_ens ** 2).mean())), MA=float(M.off_ens.abs().mean()), res_RMS=float(np.sqrt((M.res_ens ** 2).mean())))
R["offset_add"] = dict(RMS=float(np.sqrt((M.off_add ** 2).mean())), MA=float(M.off_add.abs().mean()), res_RMS=float(np.sqrt((M.res_add ** 2).mean())))
S = M.groupby("series").agg(n=("Cc", "size"), off_ens=("off_ens", "first"), off_add=("off_add", "first"), group=("group", "first")).reset_index()
S["family"] = [FAM[np.where(SER == s)[0][0]] for s in S.series]; S["cls"] = [CLS[np.where(SER == s)[0][0]] for s in S.series]
w = S.n.to_numpy(float)
def wcorr(a, b, w):
    a = a - np.average(a, weights=w); b = b - np.average(b, weights=w)
    return float(np.sum(w * a * b) / np.sqrt(np.sum(w * a * a) * np.sum(w * b * b)))
R["offset_corr_ens_add"] = dict(pearson_w=wcorr(S.off_ens.values, S.off_add.values, w), spearman=float(spearmanr(S.off_ens, S.off_add)[0]), series=int(len(S)))
bs = []
for _ in range(NB):
    k = rng.integers(0, len(S), len(S)); bs.append(wcorr(S.off_ens.values[k], S.off_add.values[k], w[k]))
R["offset_corr_ens_add"]["CI"] = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
R["offset_same_sign"] = int((np.sign(S.off_ens) == np.sign(S.off_add)).sum())

# ---------------- B. shrinkage of series levels (all 79 series and 32 multi-member series)
T["predAdd_B"] = B.set_index("pos").loc[T.pos, "add"].values
Am = A.groupby("pos").agg(predA=("pred", "mean"), addA=("add", "mean")).reset_index()
T = T.merge(Am[["pos", "addA"]], on="pos", how="left")
G = T.groupby("series").agg(n=("Cc", "size"), m=("Cc", "mean"), pB=("predB", "mean"), aB=("predAdd_B", "mean"), pA=("predA", "mean"), aA=("addA", "mean"),
                            cls=("cls", "first"), family=("family", "first"), group=("group", "first")).reset_index()
def slope(x, yv, w=None):
    ok = np.isfinite(x) & np.isfinite(yv); x, yv = x[ok], yv[ok]; w = None if w is None else w[ok]
    return float(np.polyfit(x, yv, 1, w=None if w is None else np.sqrt(w))[0]), int(ok.sum())
def boot_slope(x, yv, groups):
    out = []; ug = np.unique(groups)
    for _ in range(NB):
        pick = rng.choice(ug, len(ug)); idx = np.concatenate([np.where(groups == u)[0] for u in pick])
        if np.ptp(x[idx]) > 0: out.append(np.polyfit(x[idx], yv[idx], 1)[0])
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]
for lab, sub in (("all", G), ("multi", G[G.n > 1])):
    for k in ("pB", "aB", "pA", "aA"):
        s, n = slope(sub.m.to_numpy(), sub[k].to_numpy())
        ok = np.isfinite(sub[k].to_numpy())
        ci = boot_slope(sub.m.to_numpy()[ok], sub[k].to_numpy()[ok], sub.series.to_numpy()[ok]) if k in ("pB", "aB") else None
        R[f"slope_{lab}_{k}"] = dict(slope=s, series=n, CI=ci)
# within-class slopes, regime B ensemble, all series
R["slope_by_class_B"] = {c: dict(zip(("slope", "series"), slope(s.m.to_numpy(), s.pB.to_numpy()))) for c, s in G.groupby("cls")}
G.to_csv(OUT / "series_levels.csv", index=False)

# ---------------- head-group terms from the full data (reference: C12 linear tail, no EO or PO), series bootstrap
full = fit(np.arange(N))
def head_terms(m):
    bc = {c: m["b"][len(m["fams"]) + k] for k, c in enumerate(CLASSES)}
    out = {}
    for f in m["fams"]:
        c = pd.Series(CLS[FAM == f]).mode()[0]; out[f] = m["head"][f] + bc[c] * REFC
    return out, bc
ht, bc = head_terms(full)
fam_cls = {f: pd.Series(CLS[FAM == f]).mode()[0] for f in ht}
useries = np.unique(SER); boot = {f: [] for f in ht}; bcb = {c: [] for c in CLASSES}; eob = []
for _ in range(NB):
    pick = rng.choice(useries, len(useries)); idx = np.concatenate([np.where(SER == s)[0] for s in pick])
    m = fit(idx); h_, b_ = head_terms(m)
    for f, v in h_.items(): boot[f].append(v)
    for c in CLASSES: bcb[c].append(b_[c])
    k0 = len(m["fams"]) + 4; eob.append((m["b"][k0], m["b"][k0 + 1], m["b"][k0 + 2]))
HT = pd.DataFrame([dict(family=f, cls=fam_cls[f], molecules=int((FAM == f).sum()), series=int(len(set(SER[FAM == f]))), head_C12=ht[f],
                        low=np.percentile(boot[f], 2.5), high=np.percentile(boot[f], 97.5)) for f in ht]).sort_values(["cls", "head_C12"])
HT.to_csv(OUT / "head_group_terms.csv", index=False)
k0 = len(full["fams"]) + 4
eob = np.array(eob)
R["slopes_full"] = {**{f"C_{c}": [float(full["b"][len(full["fams"]) + k]), float(np.percentile(bcb[c], 2.5)), float(np.percentile(bcb[c], 97.5))] for k, c in enumerate(CLASSES)},
                    "EO_nonionic": [float(full["b"][k0]), *np.percentile(eob[:, 0], [2.5, 97.5]).tolist()],
                    "EO_ionic": [float(full["b"][k0 + 1]), *np.percentile(eob[:, 1], [2.5, 97.5]).tolist()],
                    "PO": [float(full["b"][k0 + 2]), *np.percentile(eob[:, 2], [2.5, 97.5]).tolist()],
                    "n_shape": int(len(full["b"]) - k0 - 3)}
pfull = design(np.arange(N), full["fams"]) @ full["b"]
R["full_fit"] = {**mets(y - pfull), "R2": r2(y, pfull), "params": int(len(full["b"]))}

# share of the ensemble series offset explained by the head-group term: offset vs (head term of the series' family - class mean of the
# head terms of the other clusters' families), molecule-weighted, multi-member series
dev = []
for _, row in S.iterrows():
    g = row.group; c = row.cls
    others = [f for f in ht if fam_cls[f] == c and np.any((FAM == f) & (GRP != g))]
    if others:
        wts = [((FAM == f) & (GRP != g)).sum() for f in others]
        dev.append(ht[row.family] - np.average([ht[f] for f in others], weights=wts))
    else:
        dev.append(np.nan)
S["head_dev"] = dev
ok = np.isfinite(S.head_dev)
R["offset_vs_headdev"] = dict(series=int(ok.sum()), pearson_w=wcorr(S.off_ens[ok].values, S.head_dev[ok].values, w[ok]), spearman=float(spearmanr(S.off_ens[ok], S.head_dev[ok])[0]),
                             slope=float(np.polyfit(S.head_dev[ok], S.off_ens[ok], 1, w=np.sqrt(w[ok]))[0]))
S.to_csv(OUT / "series_offsets.csv", index=False)

# ---------------- C. head dependence of measured increments
P = pd.read_csv(ROOT / "results/structure_insight/increment_pairs.csv")
P["ser"] = P["cluster"]   # increment series as in Table S5: the structural series for CH2; edit | family | tail carbons for EO and PO
def fam_table(kind):
    p = P[P.kind == kind]; rows = []
    for f, q in p.groupby("family"):
        sers = q.ser.unique(); b = []
        for _ in range(NB):
            pick = rng.choice(sers, len(sers)); b.append(np.median(np.concatenate([q[q.ser == s]["observed per unit"].values for s in pick])))
        rows.append(dict(kind=kind, family=f, cls=q["class"].iloc[0], pairs=len(q), series=len(sers), median=float(q["observed per unit"].median()),
                         low=float(np.percentile(b, 2.5)) if len(sers) >= 3 else np.nan, high=float(np.percentile(b, 97.5)) if len(sers) >= 3 else np.nan))
    return pd.DataFrame(rows)
INC = pd.concat([fam_table("CH2"), fam_table("EO"), fam_table("PO")])
INC.to_csv(OUT / "increments_by_family.csv", index=False)
# series-level medians, then Kruskal-Wallis across classes (CH2) and families (EO)
sm = P.groupby(["kind", "ser", "class", "family"])["observed per unit"].median().reset_index()
ch = sm[sm.kind == "CH2"]; R["KW_CH2_class"] = dict(zip(("H", "p"), map(float, kruskal(*[g["observed per unit"].values for _, g in ch.groupby("class") if len(g) >= 2]))))
R["CH2_series_by_class"] = ch.groupby("class")["observed per unit"].agg(["size", "median"]).round(3).reset_index().values.tolist()
eo = sm[sm.kind == "EO"]; eo = eo.assign(ionic=eo["class"] != "non_ionic")
R["EO_series_ionic_vs_nonionic"] = dict(nonionic=float(eo[~eo.ionic]["observed per unit"].median()), ionic=float(eo[eo.ionic]["observed per unit"].median()),
                                         n_nonionic=int((~eo.ionic).sum()), n_ionic=int(eo.ionic.sum()))
# EO increment against tail length and against EO number (nonionic pairs); CH2 increment against EO number (alcohol ethoxylates)
rowmap = T.set_index("row")
def attr(r, col): return float(rowmap.loc[int(r), col]) if int(r) in rowmap.index else np.nan
P["tailC"] = [np.mean([attr(a, "S_tailC_total"), attr(b, "S_tailC_total")]) for a, b in zip(P["row i"], P["row j"])]
P["EOmean"] = [np.mean([attr(a, "S_nEO"), attr(b, "S_nEO")]) for a, b in zip(P["row i"], P["row j"])]
q = P[(P.kind == "EO") & (P["class"] == "non_ionic")]
R["EO_inc_vs_tail"] = dict(zip(("rho", "p"), map(float, spearmanr(q.tailC, q["observed per unit"])))) | dict(pairs=int(len(q)))
R["EO_inc_vs_EO"] = dict(zip(("rho", "p"), map(float, spearmanr(q.EOmean, q["observed per unit"])))) | dict(pairs=int(len(q)))
q2 = P[(P.kind == "CH2") & (P.family == "alcohol ethoxylate")]
R["CH2_inc_vs_EO_AE"] = dict(zip(("rho", "p"), map(float, spearmanr(q2.EOmean, q2["observed per unit"])))) | dict(pairs=int(len(q2)))
q3 = P[(P.kind == "CH2") & (P["class"] == "non_ionic")]
R["CH2_inc_vs_EO_nonionic"] = dict(zip(("rho", "p"), map(float, spearmanr(q3.EOmean, q3["observed per unit"])))) | dict(pairs=int(len(q3)))
P.to_csv(OUT / "increment_pairs_annotated.csv", index=False)
json.dump(R, open(OUT / "results.json", "w"), indent=1, default=float)
print(json.dumps(R, indent=1, default=lambda v: round(float(v), 3))[:6000])
print(HT.round(2).to_string(index=False))
print(INC.round(3).to_string(index=False))
