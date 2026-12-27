"""Figure 6: head-group terms, series offsets, and structural increments (inputs: head_group_analysis/outputs).  Usage: python fig_chem.py <out_dir>"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from style import OK, COL2, panel
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(sys.argv[1]); CH = Path(__file__).resolve().parents[1] / "head_group_analysis/outputs"
R = json.load(open(CH / "results.json"))
CC = {"nonionic": OK["blue"], "non_ionic": OK["blue"], "anionic": OK["red"], "cationic": OK["green"], "extended": OK["orange"]}
CN = {"nonionic": "Nonionic", "anionic": "Anionic", "cationic": "Cationic", "extended": "Extended"}
G = pd.read_csv(CH / "series_levels.csv"); S = pd.read_csv(CH / "series_offsets.csv"); HT = pd.read_csv(CH / "head_group_terms.csv")
P = pd.read_csv(CH / "increment_pairs_annotated.csv")
fig, axes = plt.subplots(2, 2, figsize=(COL2, 6.3), layout="constrained")

# (a) series levels, predicted against measured
ax = axes[0, 0]; lim = (-6.2, 7.0)
ax.plot(lim, lim, ls="--", color=OK["grey"], lw=0.8)
a = G[G.pA.notna()]
ax.scatter(a.m, a.pA, s=22, facecolor="white", edgecolor="#555555", lw=0.8, zorder=3, label="Regime A (33 series)")
for c, g in G.groupby("cls"):
    ax.scatter(g.m, g.pB, s=24, color=CC[c], lw=0.3, edgecolor="white", zorder=4)
x = np.linspace(-6, 6.8, 10)
for col, k, ls, lab in (("#555555", "pA", "-", "A"), (OK["black"], "pB", "-", "B")):
    d = G[G[k].notna()]; b = np.polyfit(d.m, d[k], 1); ax.plot(x, np.polyval(b, x), color=col, lw=1.0, ls=ls if k == "pA" else ":")
sA, sB = R["slope_all_pA"]["slope"], R["slope_all_pB"]
ax.text(0.03, 0.97, f"slope, Regime A: {sA:.2f}\nslope, Regime B: {sB['slope']:.2f} [{sB['CI'][0]:.2f}, {sB['CI'][1]:.2f}]", transform=ax.transAxes, va="top", fontsize=7.8)
h = [Line2D([], [], marker="o", ls="", mfc="white", mec="#555555", label="Regime A"), *[Line2D([], [], marker="o", ls="", color=CC[c], label=f"Regime B, {CN[c].lower()}") for c in CN]]
ax.legend(handles=h, loc="lower right", fontsize=7.2, handletextpad=0.2, borderaxespad=0.3)
ax.set_xlim(lim); ax.set_ylim(lim); ax.set_xlabel("Measured series mean $C_c$"); ax.set_ylabel("Predicted series mean $C_c$")
ax.set_title("Series levels for held-out clusters are compressed", loc="left"); panel(ax, "a", -0.17)

# (b) head-group terms
ax = axes[0, 1]
H = HT[HT.molecules >= 3].copy(); order = ["anionic", "cationic", "extended", "nonionic"]
H["o"] = H.cls.map({c: i for i, c in enumerate(order)}); H = H.sort_values(["o", "head_C12"], ascending=[False, True]).reset_index(drop=True)
yy = np.arange(len(H))
for i, r in H.iterrows():
    multi = r.series >= 2
    if multi:
        ax.plot([r.low, r.high], [i, i], color=CC[r.cls], lw=1.1)
    ax.plot(r.head_C12, i, "o", ms=5.5, color=CC[r.cls], mfc=CC[r.cls] if multi else "white", mew=1.1)
ax.set_yticks(yy); ax.set_yticklabels([f"{f} ({m})" for f, m in zip(H.family, H.molecules)], fontsize=7.6)
ax.axvline(0, color=OK["grey"], lw=0.6, ls=":")
ax.set_xlabel("Head-group term at a C$_{12}$ tail, no EO or PO ($C_c$)"); ax.set_xlim(-8, 8.5)
ax.set_title("Head-group terms of the additive model", loc="left"); panel(ax, "b", -0.58)
h = [Line2D([], [], marker="o", ls="-", color="k", label="2+ series, 95% CI"), Line2D([], [], marker="o", ls="", mfc="white", mec="k", label="one series")]
ax.legend(handles=h, loc="upper right", bbox_to_anchor=(1.0, 0.86), fontsize=7.0, handletextpad=0.3, borderaxespad=0.3)

# (c) series offsets: ensemble against additive model
ax = axes[1, 0]; lim = (-4.5, 6.5)
ax.plot(lim, lim, ls="--", color=OK["grey"], lw=0.8); ax.axhline(0, color=OK["grey"], lw=0.5); ax.axvline(0, color=OK["grey"], lw=0.5)
for c, g in S.groupby("cls"):
    ax.scatter(g.off_add, g.off_ens, s=12 + 7 * g.n, color=CC[c], alpha=0.85, lw=0.3, edgecolor="white", label=CN[c])
oc = R["offset_corr_ens_add"]
ax.text(0.03, 0.97, f"r = {oc['pearson_w']:.2f} [{oc['CI'][0]:.2f}, {oc['CI'][1]:.2f}]\nsame sign in {R['offset_same_sign']} of {oc['series']} series", transform=ax.transAxes, va="top", fontsize=7.8)
ax.set_xlim(lim); ax.set_ylim(lim); ax.set_xlabel("Series offset, additive model ($C_c$)"); ax.set_ylabel("Series offset, ensemble ($C_c$)")
ax.legend(loc="lower right", fontsize=7.2, handletextpad=0.2, borderaxespad=0.3, markerscale=0.7)
ax.set_title("Both models misplace the same series (Regime B)", loc="left"); panel(ax, "c", -0.17)

# (d) measured increments by head type (series medians)
ax = axes[1, 1]
sm = P.groupby(["kind", "ser", "class"])["observed per unit"].median().reset_index()
cats = [("CH2", "anionic"), ("CH2", "cationic"), ("CH2", "extended"), ("CH2", "non_ionic"), ("EO", "extended"), ("EO", "non_ionic"), ("PO", "extended")]
labs = []
for k, (kind, cl) in enumerate(cats):
    v = sm[(sm.kind == kind) & (sm["class"] == cl)]["observed per unit"].to_numpy()
    jit = (np.random.default_rng(k).random(len(v)) - 0.5) * 0.25
    ax.scatter(k + jit, v, s=16, color=CC[cl], alpha=0.85, lw=0.3, edgecolor="white", zorder=3)
    ax.plot([k - 0.28, k + 0.28], [np.median(v)] * 2, color="k", lw=1.4, zorder=4)
    labs.append(f"{'nonionic' if cl == 'non_ionic' else cl} ({len(v)})")
ax.axhline(0, color=OK["grey"], lw=0.6); ax.axvline(3.5, color=OK["grey"], lw=0.6, ls=":"); ax.axvline(5.5, color=OK["grey"], lw=0.6, ls=":")
ax.set_xticks(range(len(cats))); ax.set_xticklabels(labs, fontsize=7.4, rotation=30, ha="right", rotation_mode="anchor")
for xc, t in ((1.5, "CH$_2$, per carbon"), (4.5, "EO, per unit"), (6.0, "PO")):
    ax.text(xc, 0.80, t, ha="center", va="top", fontsize=7.8); ax.set_ylabel("Measured $\\Delta C_c$ per unit (series median)")
ax.set_ylim(-1.3, 0.85); ax.set_xlim(-0.6, 6.6)
ax.set_title("Measured increments depend on the head type", loc="left"); panel(ax, "d", -0.17)
fig.savefig(OUT / "Figure_6.png"); plt.close(fig)
print("ok", sB, sA)
