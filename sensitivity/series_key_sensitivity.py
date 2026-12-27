"""Series-key sensitivity (SI Table S14, stricter series key; comparison design, fixed settings, round-26 cache):
current key (any >=4-C all-carbon chain replaced by '*') against a strict key in which a branched or unsaturated tail is marked
([1*] branched, [2*] unsaturated, [3*] both), so that linear, branched and unsaturated tails form different series.
The member predictions are the cached ones; only the anchor (pairs, relatives) and lambda (inner CV) are recomputed.

Not runnable from this repository alone: it needs the cached member predictions of the comparison design that notebook 26d
writes to results_round26/v17_MVH8_gate_anchor/cache/ when it is re-run (not deposited because of size). Copy or link that
folder to sensitivity/r26cache/cache, then run from the repository root:  python sensitivity/series_key_sensitivity.py
Writes series_key_sensitivity.csv, series_keys_current_vs_strict.csv and series_key_paired.csv next to this script."""
import sys, joblib, numpy as np, pandas as pd
from pathlib import Path
from rdkit import Chem
from sklearn.linear_model import RidgeCV
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "head_group_analysis" / "engine"))
import engine26d as E
A = Path(__file__).parent; ns = E.load(cells=(1, 2, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 15, 17, 27))
N, X_all, y_all, FAM, SER = ns["N"], ns["X_all"], np.asarray(ns["y_all"], float), np.asarray(ns["FAMILY_ALL"]), np.asarray(ns["SERIES_ALL"])
DA, DU, MEMBERS, MONO = ns["DA"], ns["DU"], list(ns["MEMBERS"]), ns["MONO"]
smiles = ns["meta_raw"]["SMILES"].tolist()
ANCHOR_COLS = [c for c in MONO if c in X_all.columns]; LAMS = np.array([0.0, 0.25, 0.5, 0.75, 1.0])


def strict_key(smi, min_tail=4):
    mol = Chem.MolFromSmiles(smi)
    hc = {a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "C" and not a.GetIsAromatic() and not a.IsInRing()
          and all(n.GetSymbol() == "C" for n in a.GetNeighbors())}
    seen, tails = set(), []
    for s in hc:
        if s in seen: continue
        comp, stack = set(), [s]
        while stack:
            i = stack.pop()
            if i not in comp:
                comp.add(i); stack.extend(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in hc)
        seen |= comp
        anchors = [i for i in comp for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in comp]
        if len(comp) >= min_tail and len(anchors) == 1:
            deg = {i: sum(1 for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() in comp) for i in comp}
            br = any(d >= 3 for d in deg.values()) or deg[anchors[0]] >= 2          # branch inside the tail, or attached at a secondary carbon
            un = any(b.GetBondType() != Chem.BondType.SINGLE for b in mol.GetBonds() if b.GetBeginAtomIdx() in comp and b.GetEndAtomIdx() in comp)
            tails.append((comp, anchors[0], int(br) + 2 * int(un)))
    if not tails:
        return Chem.MolToSmiles(mol, isomericSmiles=False)
    rw = Chem.RWMol(mol); drop = []
    for comp, anchor, tag in tails:
        a = rw.GetAtomWithIdx(anchor); a.SetAtomicNum(0); a.SetNoImplicit(True); a.SetNumExplicitHs(0); a.SetIsotope(tag)
        drop += [i for i in comp if i != anchor]
    for i in sorted(drop, reverse=True):
        rw.RemoveAtom(i)
    return Chem.MolToSmiles(rw.GetMol(), isomericSmiles=True)


current = ns["meta_raw"]["SMILES"].map(ns["head_group_key"]).to_numpy()
assert (current == SER[:N]).all()
STRICT = np.array([strict_key(s) for s in smiles])
assert pd.DataFrame(dict(s=STRICT, c=current)).groupby("s").c.nunique().max() == 1, "strict key must refine the current key"
for name, k in (("current", current), ("strict", STRICT)):
    vc = pd.Series(k).value_counts(); print(f"{name}: series {len(vc)}, multi-member {int((vc >= 2).sum())}, molecules in them {int(vc[vc >= 2].sum())}")


def rmse(y, p): return float(np.sqrt(np.mean((np.asarray(y) - np.asarray(p)) ** 2)))


def anchor_fit(a, ser_all):
    a = np.asarray(a); Z = X_all.iloc[a][ANCHOR_COLS]; med = Z.median(); Z = Z.fillna(med).to_numpy(float)
    mu, sd = Z.mean(0), Z.std(0); sd[sd == 0] = 1.0; Z = (Z - mu) / sd
    ser = ser_all[a]; ya = y_all[a]; I, J = [], []
    for s_ in np.unique(ser):
        idx = np.where(ser == s_)[0]
        if len(idx) > 1:
            ii, jj = np.meshgrid(idx, idx); keep = ii != jj; I += list(ii[keep]); J += list(jj[keep])
    if not I: return None
    I, J = np.array(I), np.array(J)
    lin = RidgeCV(alphas=np.logspace(-3, 3, 25), fit_intercept=False).fit(Z[I] - Z[J], ya[I] - ya[J])
    return dict(med=med, mu=mu, sd=sd, Z=Z, ser=ser, y=ya, lin=lin)


def anchor_predict(Af, rows, ser_all):
    out = np.full(len(rows), np.nan)
    if Af is None: return out
    Zb = (X_all.iloc[rows][ANCHOR_COLS].fillna(Af["med"]).to_numpy(float) - Af["mu"]) / Af["sd"]
    for k, i in enumerate(rows):
        j = np.where(Af["ser"] == ser_all[i])[0]
        if len(j): out[k] = np.mean(Af["y"][j] + Af["lin"].predict(Zb[k][None, :] - Af["Z"][j]))
    return out


def blend(b, a, l): return np.where(np.isfinite(a), (1 - l) * b + l * a, b)


def base_of(rec, rows, train):
    P = np.column_stack([rec["preds"][m][0] for m in MEMBERS])
    known = np.isin(FAM[rows], np.unique(FAM[train]))
    return np.where(known, P.mean(1), P[:, :4].mean(1))


def run(D, prefix, ser_all):
    out = []
    for (r, f), d in sorted(D.items()):
        a, b = d["outer"]; rec = joblib.load(A / "r26cache/cache" / f"{prefix}_r{r}_f{f}_outer.joblib")
        assert np.array_equal(rec["train"], a) and np.array_equal(rec["eval"], b)
        bo = base_of(rec, b, a); ao = anchor_predict(anchor_fit(a, ser_all), b, ser_all)
        bi, ai, yi = [], [], []
        for i, (aa, bb) in enumerate(d["inner"]):
            ri = joblib.load(A / "r26cache/cache" / f"{prefix}_r{r}_f{f}_in{i}.joblib"); assert np.array_equal(ri["eval"], bb)
            bi.append(base_of(ri, bb, aa)); ai.append(anchor_predict(anchor_fit(aa, ser_all), bb, ser_all)); yi.append(y_all[bb])
        bi, ai, yi = map(np.concatenate, (bi, ai, yi))
        lam = float(LAMS[int(np.argmin([rmse(yi, blend(bi, ai, l)) for l in LAMS]))])
        for i_, row in enumerate(b):
            out.append(dict(repeat=r, split=f, row=row, Cc=y_all[row], base=bo[i_], anchor=ao[i_], lam=lam, pred=blend(bo[i_:i_ + 1], ao[i_:i_ + 1], lam)[0]))
    return pd.DataFrame(out)


res = {}
for kname, ser in (("current", np.concatenate([current, SER[N:]])), ("strict", np.concatenate([STRICT, SER[N:]]))):
    for prefix, D, sname in (("A", DA, "development (repeats 0-4)"), ("U", DU, "fresh (repeats 5-9)")):
        res[(kname, sname)] = run(D, prefix, ser)
rows = []
tag = pd.Series(STRICT).str.extract(r"\[([123])\*\]")[0].fillna("0").map({"0": "linear", "1": "branched", "2": "unsaturated", "3": "branched+unsat"}).to_numpy()
for sname in ("development (repeats 0-4)", "fresh (repeats 5-9)"):
    c, s = res[("current", sname)], res[("strict", sname)]
    assert (c.row.values == s.row.values).all()
    lost = s.anchor.isna() & c.anchor.notna()
    for sub, m in (("all", np.ones(len(c), bool)), ("molecules whose strict series has no relative in training", lost.values),
                   ("branched or unsaturated targets", tag[c.row] != "linear"), ("linear targets", tag[c.row] == "linear")):
        rows.append(dict(set=sname, subset=sub, predictions=int(m.sum()), molecules=int(c.row[m].nunique()),
                         RMSE_current_key=rmse(c.Cc[m], c.pred[m]), RMSE_strict_key=rmse(s.Cc[m], s.pred[m]),
                         RMSE_base_only=rmse(c.Cc[m], c.base[m])))
    rows.append(dict(set=sname, subset="lambda chosen (current / strict), mean", predictions=len(c), molecules=c.row.nunique(),
                     RMSE_current_key=c.groupby(["repeat", "split"]).lam.first().mean(), RMSE_strict_key=s.groupby(["repeat", "split"]).lam.first().mean(), RMSE_base_only=np.nan))
OUT = pd.DataFrame(rows); OUT.to_csv(A / "series_key_sensitivity.csv", index=False)
pd.set_option("display.width", 250); print(OUT.round(3).to_string(index=False))
pd.DataFrame(dict(row=np.arange(N), smiles=smiles, current_key=current, strict_key=STRICT, tail=tag)).to_csv(A / "series_keys_current_vs_strict.csv", index=False)
# paired bootstrap of the difference (strict - current) over molecules, all predictions
rng = np.random.default_rng(1); PAIRED = []
for sname in ("development (repeats 0-4)", "fresh (repeats 5-9)"):
    c, s = res[("current", sname)], res[("strict", sname)]; ec, es = (c.Cc - c.pred).values ** 2, (s.Cc - s.pred).values ** 2
    u = np.unique(c.row); idx = {k: np.where(c.row.values == k)[0] for k in u}; bs = []
    for _ in range(4000):
        pk = np.concatenate([idx[k] for k in rng.choice(u, len(u))]); bs.append(np.sqrt(es[pk].mean()) - np.sqrt(ec[pk].mean()))
    print(sname, "strict - current", round(np.sqrt(es.mean()) - np.sqrt(ec.mean()), 4), np.round(np.percentile(bs, [2.5, 97.5]), 4))
    PAIRED.append(dict(set=sname, d=np.sqrt(es.mean()) - np.sqrt(ec.mean()), low=np.percentile(bs, 2.5), high=np.percentile(bs, 97.5)))
pd.DataFrame(PAIRED).to_csv(A / "series_key_paired.csv", index=False)
