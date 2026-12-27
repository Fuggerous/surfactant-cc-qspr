"""One-measurement test for held-out head-group clusters (regime B; manuscript Sections 2.5.5 and 3.8, Table 6, SI Table S16).
Reveal k = 1 or 2 measured members of a held-out series and use them only through the series anchor: the ensemble members are
not refitted, and the anchor coefficients are fitted on the other six clusters.

Usage (from the repository root):  python one_measurement/one_measurement.py . <out_dir>
Inputs, all in this repository:
  head_group_analysis/inputs/molecules.csv   descriptors, reported Cc, structural series, head-group family, regime B cluster
                                             ('group') and the regime B prediction of the analysis design ('predB', fixed settings)
  results/round26/v17_MVH8_gate_anchor/predictions_regimeB.csv   regime B predictions of the comparison design (nested random search)
Outputs: one_measurement_predictions.csv, one_measurement_summary.csv, one_measurement_by_group.csv (as in results/one_measurement/).
The original run read the same arrays from a pickled state of notebook 26d and from the development outputs of notebook 24;
this version reads them from the deposited tables and reproduces results/one_measurement/ to within floating-point
rounding (largest difference about 2e-12; checked before deposit)."""
import sys, itertools
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import RidgeCV

ROOT, OUT = Path(sys.argv[1]), Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
mol = pd.read_csv(ROOT / "head_group_analysis/inputs/molecules.csv").sort_values("pos").reset_index(drop=True)
assert (mol.pos.to_numpy() == np.arange(len(mol))).all()
N = len(mol); X_all = mol; y = mol.Cc.to_numpy(float)
SER = mol.series.to_numpy(); SG = mol.group.to_numpy(); FAM = mol.family.to_numpy()
MONO = ["S_tailC_total", "S_tailC_max", "H_logP_tail", "H_logP_head", "S_tail_over_head", "S_nPO", "S_nEO", "H_EO_per_tailC", "H_griffin", "H_OH_head"]
ANCHOR_COLS = [c for c in MONO if c in X_all.columns]; assert len(ANCHOR_COLS) == 10
LAMS = [0.25, 0.5, 0.75, 1.0]; LAM0 = 0.5            # 0.5: weight of the final model and of 14 of 20 development splits


def anchor_fit(a):                                    # as in notebook 26d (E1), training rows only
    Z = X_all.iloc[a][ANCHOR_COLS]; med = Z.median(); Z = Z.fillna(med).to_numpy(float)
    mu, sd = Z.mean(0), Z.std(0); sd[sd == 0] = 1.0; Z = (Z - mu) / sd
    ser = SER[a]; ya = y[a]; I, J = [], []
    for s_ in np.unique(ser):
        idx = np.where(ser == s_)[0]
        if len(idx) > 1:
            ii, jj = np.meshgrid(idx, idx); keep = ii != jj; I += list(ii[keep]); J += list(jj[keep])
    I, J = np.array(I), np.array(J)
    lin = RidgeCV(alphas=np.logspace(-3, 3, 25), fit_intercept=False).fit(Z[I] - Z[J], ya[I] - ya[J])
    return dict(med=med, mu=mu, sd=sd, lin=lin)


def z_of(A, rows):
    return (X_all.iloc[rows][ANCHOR_COLS].fillna(A["med"]).to_numpy(float) - A["mu"]) / A["sd"]


def anchor_from(A, target, revealed):
    zt, zr = z_of(A, [target])[0], z_of(A, list(revealed))
    return float(np.mean(y[list(revealed)] + A["lin"].predict(zt[None, :] - zr)))


# base predictions for regime B (anchor inactive): analysis design (fixed settings) and comparison design (nested random search)
b24 = mol.predB.to_numpy(float)                       # analysis design, fixed settings (notebook 24, adopted model, regime B)
r26 = pd.read_csv(ROOT / "results/round26/v17_MVH8_gate_anchor/predictions_regimeB.csv")
b26 = r26[r26.protocol == "nested"].set_index("row").pred.reindex(range(N)).to_numpy()
assert np.isfinite(b24).all() and np.isfinite(b26).all()
assert np.allclose(r26[r26.protocol == "nested"].set_index("row").Cc.reindex(range(N)), y)
BASES = {"analysis design (fixed settings)": b24, "comparison design (nested random search)": b26}

rec = []                                   # one row per (base, k, revealed set, target)
for g in np.unique(SG):
    test = np.where(SG == g)[0]; train = np.where(SG != g)[0]
    assert not np.isin(SER[test], SER[train]).any()
    A = anchor_fit(train)
    for s_ in np.unique(SER[test]):
        mem = test[SER[test] == s_]
        if len(mem) < 2:
            continue
        for k in (1, 2):
            if len(mem) < k + 1:
                continue
            for revealed in itertools.combinations(mem, k):
                for t in mem:
                    if t in revealed:
                        continue
                    anc = anchor_from(A, t, revealed)
                    for bname, base in BASES.items():
                        row = dict(base=bname, group=int(g), series=s_, n_series=len(mem), k=k, revealed=",".join(map(str, revealed)),
                                   target=int(t), Cc=y[t], zero_shot=base[t], anchor=anc, family=FAM[t])
                        for lam in LAMS:
                            row[f"pred_lam{lam}"] = (1 - lam) * base[t] + lam * anc
                        rec.append(row)
D = pd.DataFrame(rec); D.to_csv(OUT / "one_measurement_predictions.csv", index=False)


def per_molecule(d, col):
    """Mean squared error per target over the revealed sets that leave it out."""
    return d.assign(se=(d[col] - d.Cc) ** 2).groupby(["group", "series", "target"]).se.mean()


def summary(d, lam_col):
    m0 = per_molecule(d, "zero_shot"); mk = per_molecule(d, lam_col)
    return np.sqrt(m0.mean()), np.sqrt(mk.mean()), m0, mk


def boot_groups(m0, mk, B=4000, seed=7, unit="group"):
    df = pd.DataFrame({"m0": m0, "mk": mk}).reset_index()
    keys = df[unit].unique(); rng = np.random.default_rng(seed); idx = {k: df.index[df[unit] == k].to_numpy() for k in keys}
    out = []
    for _ in range(B):
        pick = np.concatenate([idx[k] for k in rng.choice(keys, len(keys))])
        out.append(np.sqrt(df.m0[pick].mean()) - np.sqrt(df.mk[pick].mean()))
    return np.percentile(out, [2.5, 97.5])


rows = []
for bname in BASES:
    for k in (1, 2):
        d = D[(D.base == bname) & (D.k == k)]
        for lam in LAMS:
            r0, rk, m0, mk = summary(d, f"pred_lam{lam}")
            lo_g, hi_g = boot_groups(m0, mk); lo_s, hi_s = boot_groups(m0, mk, unit="series")
            per_g = pd.DataFrame({"m0": m0, "mk": mk}).groupby(level="group").mean()
            better = int((per_g.mk < per_g.m0).sum())
            rows.append(dict(base=bname, k=k, lam=lam, molecules=len(m0), series=d.series.nunique(), groups=d.group.nunique(),
                             rmse_zero_shot=r0, rmse_k=rk, reduction=r0 - rk, red_low_group=lo_g, red_high_group=hi_g,
                             red_low_series=lo_s, red_high_series=hi_s, groups_improved=f"{better} / {len(per_g)}",
                             mae_zero_shot=float(np.sqrt(m0).mean()) if False else np.nan))
S = pd.DataFrame(rows); S.to_csv(OUT / "one_measurement_summary.csv", index=False)

# per group (analysis design, lambda 0.5): zero-shot over all molecules of the group, and k = 0 / 1 / 2 on series molecules
pg = []
b = BASES["analysis design (fixed settings)"]
for g in np.unique(SG):
    allm = np.where(SG == g)[0]
    d1 = D[(D.base.str.startswith("analysis")) & (D.k == 1) & (D.group == g)]
    d2 = D[(D.base.str.startswith("analysis")) & (D.k == 2) & (D.group == g)]
    fams = pd.Series(FAM[allm]).value_counts()
    rec_ = dict(group=f"G{g}", molecules=len(allm), families="; ".join(f"{f} ({n})" for f, n in fams.items()),
                rmse_all_zero_shot=float(np.sqrt(np.mean((b[allm] - y[allm]) ** 2))),
                series_multi=int(d1.series.nunique()), molecules_in_multi=int(d1.target.nunique()))
    if len(d1):
        r0, r1, *_ = summary(d1, "pred_lam0.5"); rec_.update(rmse_k0_series=r0, rmse_k1=r1)
    if len(d2):
        r0b, r2, *_ = summary(d2, "pred_lam0.5"); rec_.update(rmse_k0_series_k2set=r0b, rmse_k2=r2, molecules_k2=int(d2.target.nunique()))
    pg.append(rec_)
PG = pd.DataFrame(pg); PG.to_csv(OUT / "one_measurement_by_group.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
print(S.drop(columns=["mae_zero_shot"]).round(3).to_string(index=False)); print(); print(PG.round(2).to_string(index=False))
