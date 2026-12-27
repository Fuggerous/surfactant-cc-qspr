"""Manuscript Figures 7 and 10, drawn from the outputs of iecr_reference_benchmark.py (Figure 7) and
iecr_scan_extension.py (Figure 10: fixed first scans first, M4 included, calibrated widths marked as retrospective).
Sized for an ACS double-column figure (7.0 in wide); no line thinner than 0.6 pt.
Usage: python make_iecr_figures.py <figure_code dir with style.py> <benchmark output dir> <figure out dir> <scan extension output dir>"""
import sys, json, math
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from style import OK, panel
COL2 = 7.0                                        # ACS double column: 4.167-7 in
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

AN, FIG = Path(sys.argv[2]), Path(sys.argv[3]); FIG.mkdir(parents=True, exist_ok=True)
R = json.load(open(AN / "results_iecr_benchmark.json")); A = R["analysis design"]
CI = pd.read_csv(AN / "A_mae_series_ci.csv"); TR = pd.read_csv(AN / "A_per_target_analysis_design.csv")
PT = pd.read_csv(AN / "B_per_target_locked.csv")
METH = ["M0", "M1", "M2", "M3", "M4", "M5"]
COL = {"M0": OK["grey"], "M1": OK["sky"], "M2": OK["green"], "M3": OK["orange"], "M4": OK["purple"], "M5": OK["blue"], "S0": OK["black"]}
MRK = {"M0": "o", "M1": "v", "M2": "s", "M3": "^", "M4": "D", "M5": "o", "S0": "x"}
NAME = {"M0": "M0 no reference", "M1": "M1 constant transfer", "M2": "M2 class increments", "M3": "M3 residual offset",
        "M4": "M4 learned anchor", "M5": "M5 blended anchor", "S0": "Class prior"}
INK, GRID = "#1A1A1A", "#D9D9D9"


def save(fig, stem):
    fig.savefig(FIG / f"{stem}.png", dpi=300); fig.savefig(FIG / f"{stem}.tif", dpi=650, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(FIG / f"{stem}.jpg", dpi=650, pil_kwargs={"quality": 95}); plt.close(fig)


# ============================================================ Figure 7: same-reference benchmark
fig, axs = plt.subplots(2, 2, figsize=(COL2, 5.7))
fig.subplots_adjust(left=0.17, right=0.97, top=0.95, bottom=0.09, wspace=0.42, hspace=0.42)

# (a) MAE with series-bootstrap 95% intervals, rotating and locked references
ax = axs[0, 0]; panel(ax, "a", x=-0.36)
for k, m in enumerate(METH):
    y = len(METH) - 1 - k
    for dy, design, filled in [(0.16, "rotating", True), (-0.16, "locked middle", False)]:
        r = CI[(CI.design == design) & (CI.method == m)].iloc[0]
        ax.plot([r.low, r.high], [y + dy] * 2, color=COL[m], lw=1.3, solid_capstyle="butt")
        ax.plot(r.MAE, y + dy, marker="o" if filled else "s", ms=5.2, mfc=COL[m] if filled else "white", mec=COL[m] if not filled else INK,
                mew=1.1 if not filled else 0.5, ls="none", zorder=3)
ax.set_yticks(range(len(METH))); ax.set_yticklabels([NAME[m] for m in reversed(METH)])
ax.set_ylim(-0.6, len(METH) - 0.4); ax.set_xlabel("MAE (Cc units)"); ax.set_xlim(0.4, 1.5)
ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True); ax.tick_params(axis="y", length=0)
ax.legend(handles=[Line2D([], [], marker="o", ls="none", mfc=INK, mec=INK, ms=5, label="rotating reference (118)"),
                   Line2D([], [], marker="s", ls="none", mfc="white", mec=INK, ms=5, label="middle-ranked (86)")],
          loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, handletextpad=0.3, columnspacing=1.0, borderaxespad=0.2)

# (b) per-series paired differences against M5 (rotating)
ax = axs[0, 1]; panel(ax, "b", x=-0.2)
S = TR.groupby("series").agg(n=("Cc", "size"), **{m: ("ae_" + m, "mean") for m in METH})
rng = np.random.default_rng(7)
for k, m in enumerate(METH[:-1]):
    d = S[m] - S["M5"]; xs = k + rng.uniform(-0.22, 0.22, len(d))
    ax.scatter(xs, d, s=6 + 3.0 * S.n, color=COL[m], alpha=0.55, lw=0.6, edgecolor="white", zorder=2)
    est, lo, hi = A[f"M5-{m}"]["series"]; ax.errorbar(k + 0.36, -est, yerr=[[-est - (-hi)], [(-lo) - (-est)]], fmt="D", color=INK, ms=4, lw=1.0, capsize=2, zorder=4)
    w, n = A[f"M5-{m}"]["series_wins"]; ax.text(k, 2.08, f"{w}/{n}", ha="center", va="bottom", fontsize=7.5, color=INK)
ax.axhline(0, color=INK, lw=0.7, ls="--", zorder=1)
ax.set_xticks(range(5)); ax.set_xticklabels(["M0", "M1", "M2", "M3", "M4"]); ax.set_xlim(-0.6, 4.75); ax.set_ylim(-1.6, 2.35)
ax.set_ylabel("Series MAE minus M5 MAE (Cc units)")
ax.text(4.7, -1.5, "below zero: M5 worse", ha="right", va="bottom", fontsize=7.2, color="#555555")

# (c) reference rule
ax = axs[1, 0]; panel(ax, "c", x=-0.36)
rules = ["shortest", "middle", "longest"]; xs = np.arange(3)
lab_y = {}
for m in METH:
    ys = [A["rule_" + r]["MAE_" + m] for r in rules]
    ax.plot(xs, ys, color=COL[m], lw=1.4 if m in ("M2", "M5") else 1.0, marker=MRK[m], ms=4.5, mfc=COL[m], mec="white", mew=0.6, zorder=3)
    lab_y[m] = ys[-1]
order = sorted(METH, key=lambda m: lab_y[m]); placed = []
for m in order:                                   # direct labels without overlap
    y = lab_y[m]
    if placed: y = max(y, placed[-1] + 0.055)
    placed.append(y); ax.text(2.12, y, m, va="center", ha="left", fontsize=7.8, color=INK)
ax.set_xticks(xs); ax.set_xticklabels(["shortest\nrank", "middle rank\n(primary rule)", "longest\nrank"]); ax.set_xlim(-0.25, 2.45)
ax.set_ylabel("MAE, 86 targets (Cc units)"); ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)

# (d) error in the reference value
ax = axs[1, 1]; panel(ax, "d", x=-0.2)
sds = [0.0, 0.1, 0.27, 0.5]; lab_y = {}
for m in METH:
    ys = [A["rotating"]["MAE_" + m]] + [A["noise"][str(s)][m] for s in sds[1:]]
    ax.plot(sds, ys, color=COL[m], lw=1.4 if m in ("M2", "M5") else 1.0, ls="--" if m == "M0" else "-", marker=MRK[m], ms=4.5,
            mfc=COL[m], mec="white", mew=0.6, zorder=3)
    lab_y[m] = ys[-1]
order = sorted(METH, key=lambda m: lab_y[m]); placed = []
for m in order:
    y = lab_y[m]
    if placed: y = max(y, placed[-1] + 0.045)
    placed.append(y); ax.text(0.515, y, m, va="center", ha="left", fontsize=7.8, color=INK)
ax.axvline(0.27, color="#777777", lw=0.7, ls=":"); ax.text(0.262, 0.855, "spread of repeated\nreports in D3", fontsize=7.0, color="#555555", va="center", ha="right")
ax.set_xlim(-0.02, 0.58); ax.set_ylim(0.73, 1.14); ax.set_xticks(sds); ax.set_xticklabels(["0", "0.1", "0.27", "0.5"])
ax.set_xlabel("SD of the error added to the reference Cc"); ax.set_ylabel("Expected MAE (Cc units)")
ax.grid(axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
save(fig, "Figure_7_same_reference_benchmark")

# ============================================================ Figure 10: scan study
EXT = Path(sys.argv[4])
C7 = pd.read_csv(EXT / "C_fixed7_retrieval_ci.csv").set_index("strategy")
PX = pd.read_csv(EXT / "C_per_target_locked_with_M4.csv")
CAL = pd.read_csv(EXT / "C_calibrated_scans_with_M4_and_nested.csv"); CAL = CAL[CAL.calibration.str.startswith("original")].set_index("strategy")
key = {"S0": "S0", "M0": "S1", "M1": "M1", "M2": "M2", "M3": "M3", "M4": "M4", "M5": "M5"}
ORDER = ["S0", "M0", "M1", "M2", "M3", "M4", "M5"]
fig, axs = plt.subplots(1, 2, figsize=(COL2, 3.15), gridspec_kw={"width_ratios": [1, 1.2]})
fig.subplots_adjust(left=0.165, right=0.985, top=0.93, bottom=0.155, wspace=0.32)

# (a) fixed 7-point first scan (+-1.2 HLD units): share of optima inside, 95% series-bootstrap interval
ax = axs[0]; panel(ax, "a", x=-0.52)
for k, m in enumerate(ORDER):
    y = len(ORDER) - 1 - k; r = C7.loc[key[m]]
    ax.plot([r.low, r.high], [y, y], color=COL[m], lw=1.3, solid_capstyle="butt")
    filled = m not in ("S0", "M0")
    ax.plot(r.retrieval_7, y, marker=MRK[m] if m != "S0" else "D", ms=5.2, mfc=COL[m] if filled else "white", mec=COL[m] if not filled else INK,
            mew=1.1 if not filled else 0.6, ls="none", zorder=3)
    ax.text(1.005, y, f"{int(r.hits)}/{int(r.targets)}", va="center", ha="left", fontsize=7.6, color=INK, transform=ax.get_yaxis_transform())
ax.axhline(4.5, color=GRID, lw=0.6)
ax.set_yticks(range(len(ORDER))); ax.set_yticklabels([NAME[m] for m in reversed(ORDER)]); ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, len(ORDER) - 0.25); ax.set_xlim(0.4, 1.0); ax.set_xticks([0.4, 0.6, 0.8, 1.0])
ax.set_xlabel("Share of optima inside a 7-point scan")
ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.text(0.41, 6.45, "no measurement", fontsize=7.0, color="#555555", va="center")
ax.text(0.41, 4.4, "one measured member", fontsize=7.0, color="#555555", va="center")

# (b) share of optima inside the scan against the number of points; stars = retrospective calibrated widths (not nested)
ax = axs[1]; panel(ax, "b", x=-0.17)
for m in ORDER:
    e = PX[PX.strategy == key[m]].abs_e.values; kk = np.arange(0, 13)
    ax.plot(2 * kk + 1, [(e <= 0.4 * k + 1e-12).mean() for k in kk], color=COL[m], lw=1.4 if m in ("M2", "M5") else 1.0,
            ls="--" if m == "S0" else "-", marker=MRK[m], ms=3.4, mfc=COL[m], mec="white" if m != "S0" else COL[m], mew=0.6, label=NAME[m])
    c = CAL.loc[key[m]]
    ax.plot(c.mean_points, c.retrieval, marker="*", ms=9, mfc=COL[m], mec=INK, mew=0.6, ls="none", zorder=6 if m in ("M2", "M5") else 5)
ax.axvline(7, color="#777777", lw=0.7, ls=":"); ax.axhline(0.9, color="#777777", lw=0.7, ls=":")
ax.text(7.35, 0.03, "7-point scan (±1.2)", fontsize=7.0, color="#555555", rotation=90, va="bottom", ha="left")
ax.set_xlim(0, 26); ax.set_ylim(0, 1.02); ax.set_xticks([1, 5, 9, 13, 17, 21, 25])
ax.set_xlabel("Scan points (spacing at most 0.4 HLD units)"); ax.set_ylabel("Share of optima inside the scan")
h_, l_ = ax.get_legend_handles_labels()
h_.append(Line2D([], [], marker="*", ls="none", ms=8, mfc="white", mec=INK, mew=0.6)); l_.append("calibrated width (retrospective)")
ax.legend(h_, l_, loc="lower right", fontsize=6.7, handlelength=1.8, borderaxespad=0.2, labelspacing=0.25)
ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
save(fig, "Figure_10_scan_study")
print("ok")
