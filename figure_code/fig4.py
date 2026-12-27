"""SI Figure S3: model development and tuning (comparison design, rounds 26 and 27; inputs in results/round26, results/round27
and figure_code/inputs), with the model codes replaced by names.  Usage: python fig4.py <out_dir>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from style import OK, COL2, panel
import matplotlib.pyplot as plt

OUT = Path(sys.argv[1])
ROOT = Path(__file__).resolve().parents[1]
UP = ROOT / "results"
R26, R27 = UP / "round26", UP / "round27"
T = Path(__file__).resolve().parent / "inputs"
VERS = ["v6_MV", "v7_MVH", "v9_MVH8_gate", "v17_MVH8_gate_anchor", "Q3_monotone"]
LAB = {"v6_MV": "Base\nensemble", "v7_MVH": "Hybrid\nensemble", "v9_MVH8_gate": "Gated\nensemble", "v17_MVH8_gate_anchor": "Adopted\nmodel",
       "Q3_monotone": "Monotone\nvariant"}
SETLAB = {"Test": "development repeats", "Unseen": "confirmation repeats"}


def tctu(root, v):
    return pd.read_csv(root / v / "train_cv_test_unseen.csv").set_index(["protocol", "set"])


fig = plt.figure(figsize=(COL2, 8.6), layout="constrained")
gs = fig.add_gridspec(3, 2, height_ratios=[1, 1, 1.05])
x = np.arange(len(VERS)); check = []
for k_ax, (setname, letter, ttl) in enumerate((("Test", "a", "Regime A, development repeats 0–4"), ("Unseen repeats 5-9", "b", "Regime A, confirmation repeats 5–9"))):
    ax = fig.add_subplot(gs[0, k_ax])
    arms = (("nested, Bayesian", R27, "nested", "o", OK["blue"], True), ("nested, random", R26, "nested", "o", OK["sky"], False),
            ("non-nested, Bayesian", R27, "regular", "s", OK["red"], True))
    for k, (lab, root, proto, mk, c, filled) in enumerate(arms):
        d = [tctu(root, v).loc[(proto, setname)] for v in VERS]
        y = np.array([r.RMSE for r in d]); lo = np.array([r["RMSE low"] for r in d]); hi = np.array([r["RMSE high"] for r in d])
        ax.errorbar(x + (k - 1) * 0.2, y, yerr=[y - lo, hi - y], fmt=mk, color=c, mfc=c if filled else "white", ms=5, capsize=2.2, lw=0.9, label=lab)
        check.append((setname, lab, np.round(y, 3).tolist()))
    dfl = tctu(R26, "v17_default").loc[("fixed", setname)]
    ax.errorbar([3 + 0.4], [dfl.RMSE], yerr=[[dfl.RMSE - dfl["RMSE low"]], [dfl["RMSE high"] - dfl.RMSE]], fmt="D", color=OK["green"], ms=5, capsize=2.2, lw=0.9,
                label="library defaults")
    check.append((setname, "defaults", round(float(dfl.RMSE), 3)))
    ax.set_xticks(x); ax.set_xticklabels([LAB[v] for v in VERS]); ax.set_ylabel("RMSE (Cc units)"); ax.set_title(ttl, loc="left")
    ax.set_ylim(0.5, 1.25); ax.set_xlim(-0.5, 4.6); panel(ax, letter, x=-0.17)
    if k_ax == 0: ax.legend(loc="upper center", ncol=2, fontsize=7.4, columnspacing=0.6, handletextpad=0.2, handlelength=1.2, borderaxespad=0.3)
# (c) regime B
ax = fig.add_subplot(gs[1, 0]); rb = pd.concat([pd.read_csv(R26 / v / "performance.csv") for v in VERS]); rb = rb[rb.regime == "B"]
for k, (proto, mk, c, lab) in enumerate((("nested", "o", OK["sky"], "nested, random"), ("regular", "s", OK["red"], "non-nested, random"), ("fixed", "^", OK["grey"], "fixed settings"))):
    d = rb[rb.protocol == proto].set_index("version").loc[VERS]
    ax.errorbar(x + (k - 1) * 0.2, d.RMSE, yerr=[d.RMSE - d["RMSE low"], d["RMSE high"] - d.RMSE], fmt=mk, color=c, mfc=c if proto != "nested" else "white", ms=5,
                capsize=2.2, lw=0.9, label=lab)
    check.append(("B", proto, d.RMSE.round(3).tolist()))
ax.set_xticks(x); ax.set_xticklabels([LAB[v] for v in VERS]); ax.set_ylabel("RMSE (Cc units)")
ax.set_title("Regime B, held-out head-group clusters", loc="left"); ax.set_ylim(1.1, 2.15); ax.legend(loc="upper center", ncol=3, fontsize=7.4, columnspacing=0.6, handletextpad=0.2, handlelength=1.2, borderaxespad=0.3)
panel(ax, "c", x=-0.17)
# (d) each version against the adopted model, nested Bayesian search
ax = fig.add_subplot(gs[1, 1]); L = pd.read_csv(T / "v3_ladder_vs_adopted.csv"); L = L[(L.protocol == "nested") & (L.version != "v17_MVH8_gate_anchor")]
order = ["v6_MV", "v7_MVH", "v9_MVH8_gate", "Q3_monotone"]; yy = np.arange(len(order))[::-1]
for k, (s, c, mk) in enumerate((("Test", OK["blue"], "o"), ("Unseen", OK["green"], "D"))):
    d = L[L.set == s].set_index("version").loc[order]
    off = 0.13 if k == 0 else -0.13
    ax.errorbar(d.d_vs_adopted, yy + off, xerr=[d.d_vs_adopted - d.low, d.high - d.d_vs_adopted], fmt=mk, color=c, ms=5, capsize=2.2, lw=0.9, label=SETLAB[s])
    for (v, r), yv in zip(d.iterrows(), yy):
        if pd.notna(r["p Holm"]):
            ax.text(r.high + 0.008, yv + off, f"p = {r['p Holm']:.3f}", fontsize=7.3, va="center", color=c)
    check.append(("vs adopted", s, d.d_vs_adopted.round(3).tolist(), d["p Holm"].round(3).tolist()))
ax.axvline(0, color="k", lw=0.6, ls="--"); ax.set_yticks(yy); ax.set_yticklabels([LAB[v].replace("\n", " ") for v in order])
ax.set_xlabel("RMSE − RMSE(adopted model), nested CV (Cc units)"); ax.set_xlim(-0.05, 0.40); ax.set_ylim(-0.6, 3.6); ax.legend(loc="lower right")
ax.set_title("Each version against the adopted model", loc="left"); panel(ax, "d", x=-0.36)
# (e) learner settings against library defaults, adopted model
ax = fig.add_subplot(gs[2, 0]); TU = pd.read_csv(T / "v3_tuning_vs_defaults.csv")
arms = ["round-24 settings", "random search, nested", "Bayesian search, nested", "random search, regular", "Bayesian search, regular"]
yy = np.arange(len(arms))[::-1]
for k, (s, c, mk) in enumerate((("Test", OK["blue"], "o"), ("Unseen", OK["green"], "D"))):
    d = TU[TU.set == s].set_index("arm").loc[arms]; off = 0.13 if k == 0 else -0.13
    ax.errorbar(d.d_vs_defaults, yy + off, xerr=[d.d_vs_defaults - d.low, d.high - d.d_vs_defaults], fmt=mk, color=c, ms=5, capsize=2.2, lw=0.9, label=SETLAB[s])
    check.append(("vs defaults", s, d.d_vs_defaults.round(3).tolist()))
ax.axvline(0, color="k", lw=0.6, ls="--"); ax.set_yticks(yy)
ax.set_yticklabels(["fixed settings", "random, nested", "Bayesian, nested", "random, non-nested", "Bayesian, non-nested"])
ax.set_xlabel("RMSE − RMSE(library defaults) (Cc units)"); ax.set_ylim(-0.6, len(arms) - 0.1 + 0.7)
ax.legend(loc="upper center", ncol=2, fontsize=7.4, columnspacing=0.6, handletextpad=0.2, handlelength=1.2, borderaxespad=0.3); ax.set_title("Adopted model: ways of setting the learners", loc="left"); panel(ax, "e", x=-0.36)
# (f) optimism of non-nested CV on the development repeats
ax = fig.add_subplot(gs[2, 1]); O = pd.read_csv(T / "v3_optimism.csv")
vn = {"v6 MV": "Base", "v7 MVH": "Hybrid", "v9 MVH8 + gate": "Gated", "v17 MVH8 + gate + anchor (current)": "Adopted", "Q3 monotone + gate + anchor": "Monotone"}
o = O[O.set == "Test"]; xs = np.arange(len(vn))
for k, (srch, c, mk) in enumerate((("random (30 configurations)", OK["sky"], "o"), ("Bayesian (TPE, 100 trials)", OK["red"], "s"))):
    d = o[o.search == srch].set_index("version").loc[list(vn)]
    ax.errorbar(xs + (k - 0.5) * 0.25, d.regular_minus_nested, yerr=[d.regular_minus_nested - d.low, d.high - d.regular_minus_nested], fmt=mk, color=c, ms=5,
                capsize=2.2, lw=0.9, label={"random (30 configurations)": "random search (30)", "Bayesian (TPE, 100 trials)": "Bayesian search (100)"}[srch])
    check.append(("optimism", srch, d.regular_minus_nested.round(3).tolist()))
ax.axhline(0, color="k", lw=0.6, ls="--"); ax.set_xticks(xs); ax.set_xticklabels(list(vn.values()))
ax.set_ylabel("RMSE(non-nested) − RMSE(nested)"); ax.set_ylim(-0.115, 0.03); ax.legend(loc="upper center", ncol=2, fontsize=7.4, columnspacing=0.6, handletextpad=0.2, handlelength=1.2, borderaxespad=0.3)
ax.set_title("Optimism of non-nested CV, development repeats", loc="left"); panel(ax, "f", x=-0.24)
for f in ("png",):
    fig.savefig(OUT / f"Figure_S3.{f}")
plt.close(fig)
for c in check: print(c)
