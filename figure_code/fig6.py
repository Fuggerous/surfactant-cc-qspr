"""SI Figure S4: label shuffling, learning curve, and leverage against standardized residual, replotted from the publication-run CSVs
(results/publication_analysis) with the model codes replaced by names.  Usage: python fig6.py <out_dir>"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from style import OK, COL2, panel
import matplotlib.pyplot as plt

OUT = Path(sys.argv[1]); A = Path(__file__).resolve().parents[1] / "results/publication_analysis"
YR = pd.read_csv(A / "y_randomisation.csv"); LC = pd.read_csv(A / "learning_curve.csv"); AD = pd.read_csv(A / "applicability_domain_points.csv"); AD["name"] = AD["name"].astype(str).str.replace("\u0421", "C").str.replace("sulfossucinate", "sulfosuccinate")
R2_REAL = 0.850          # repeat-0 test R2 of the adopted model with the real labels (printed by the publication notebook, cell E-y-randomisation)

fig, axes = plt.subplots(2, 2, figsize=(COL2, 6.0), layout="constrained", gridspec_kw={"height_ratios": [1, 1.12]})
ax = axes[0, 0]
ax.hist(YR["R2 MVH8 + anchor"], bins=np.arange(-1.0, -0.2, 0.08), color=OK["grey"], label="shuffled training $C_c$ (10 refits)")
ax.axvline(R2_REAL, color=OK["blue"], lw=1.6, label=f"observed $C_c$ ($R^2$ = {R2_REAL:.2f})")
ax.set_xlim(-1.05, 1.0); ax.set_ylim(0, 5.2); ax.set_xlabel("Test $R^2$, adopted model (repeat 0)"); ax.set_ylabel("Number of refits")
ax.legend(loc="upper left", fontsize=7.6); ax.set_title("Label-shuffling control", loc="left"); panel(ax, "a", -0.17)
ax = axes[0, 1]
g = LC.groupby("fraction").agg(n=("training molecules (mean)", "mean"), q0=("RMSE MVH8", "mean"), q2=("RMSE MVH8 + anchor", "mean"),
                               q0lo=("RMSE MVH8", "min"), q0hi=("RMSE MVH8", "max"), q2lo=("RMSE MVH8 + anchor", "min"), q2hi=("RMSE MVH8 + anchor", "max"))
ax.fill_between(g.n, g.q0lo, g.q0hi, color=OK["grey"], alpha=0.25, lw=0); ax.plot(g.n, g.q0, "s--", color=OK["grey"], ms=4.5, label="gated ensemble (no anchor)")
ax.fill_between(g.n, g.q2lo, g.q2hi, color=OK["blue"], alpha=0.22, lw=0); ax.plot(g.n, g.q2, "o-", color=OK["blue"], ms=4.5, label="adopted model (with anchor)")
ax.set_xlabel("Training molecules"); ax.set_ylabel("Test RMSE, repeat 0 (Cc units)"); ax.legend(loc="upper right", fontsize=7.6)
ax.set_ylim(0.68, 1.06); ax.set_title("Learning curve", loc="left"); panel(ax, "b", -0.17)
stats = {}
for ax, (setname, col, ttl), L in zip(axes[1], (("coverage test", OK["blue"], "Regime A, development repeats"),
                                                ("leave-one-group-out", OK["red"], "Regime B, held-out head-group clusters")), "cd"):
    t = AD[AD.set == setname]; out_ = t["h/h*"] > 1
    stats[setname] = (len(t), out_.mean(), t.loc[out_, "abs error"].mean(), t.loc[~out_, "abs error"].mean())
    ax.scatter(t["h/h*"], t["std residual"], s=7 if L == "c" else 14, color=col, alpha=0.45 if L == "c" else 0.8, lw=0)
    ax.axvline(1, color=OK["black"], ls="--", lw=0.8); [ax.axhline(v, color=OK["grey"], ls=":", lw=0.8) for v in (-3, 3)]
    big = t[t["std residual"].abs() > 3].sort_values("std residual", key=np.abs, ascending=False).drop_duplicates("pos").head(6).sort_values("std residual")
    last = -np.inf; yr = t["std residual"].max() - t["std residual"].min()
    for _, o in big.iterrows():
        ylab = max(o["std residual"], last + 0.045 * yr); last = ylab
        ax.annotate((str(o["name"]) if len(str(o["name"])) <= 34 else str(o["name"])[:33] + "…"), (o["h/h*"], o["std residual"]), xytext=(o["h/h*"] * 1.3, ylab), fontsize=6.8, va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.4, color=OK["grey"]))
    n, sh, mo, mi = stats[setname]
    ax.text(0.02 if L == "c" else 0.98, 0.98 if L == "c" else 0.62, f"beyond $h^*$: {sh * 100:.1f}% of {n}\nMAE beyond / within: {mo:.2f} / {mi:.2f}", transform=ax.transAxes, fontsize=7.4, va="top" if L == "c" else "center", ha="left" if L == "c" else "right",
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.5))
    ax.set_xscale("log"); ax.set_xlim(t["h/h*"].min() / 1.6, t["h/h*"].max() * (8 if L == "c" else 30)); ax.set_ylim(min(-7.5, t["std residual"].min() - 0.8), 9.6)
    ax.set_xlabel("Leverage, $h/h^*$ (log scale)"); ax.set_title(ttl, loc="left"); panel(ax, L, -0.17)
axes[1, 0].set_ylabel("Standardized residual")
fig.savefig(OUT / "Figure_S4.png"); plt.close(fig)
for k, v in stats.items(): print(k, v[0], round(v[1], 4), round(v[2], 3), round(v[3], 3))
print("best shuffled R2", YR["R2 MVH8 + anchor"].max().round(3))
