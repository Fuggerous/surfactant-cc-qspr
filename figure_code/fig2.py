"""Figure 2: structure of the model, drawn as a vector schematic.  Usage: python fig2.py <out_dir>"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from style import OK, COL2
from schem import frame, box, arrow, surfactant, LIGHT, INK
import matplotlib.pyplot as plt

OUT = Path(sys.argv[1])
fig, axes = plt.subplots(2, 2, figsize=(COL2, 4.62))
fig.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.005, wspace=0.03, hspace=0.04)

# (a) descriptor views
ax = axes[0, 0]; frame(ax, "a", "Descriptor views")
x_end = surfactant(ax, 6.55, 5.0, n_zig=5, head="circle", color=OK["blue"], size=0.22, step=0.3)
ax.plot([6.3, 6.8], [4.62, 4.62], color=OK["blue"], lw=1.2); ax.text(6.55, 4.45, "head", fontsize=7.6, ha="center", va="top", color=OK["blue"])
ax.plot([6.85, x_end], [4.62, 4.62], color=OK["orange"], lw=1.2); ax.text((6.85 + x_end) / 2, 4.45, "tail", fontsize=7.6, ha="center", va="top", color="#A86A00")
rows = (("RDKit view", "217 RDKit descriptors", "234", LIGHT["blue"]), ("Physical view", "23 head–tail descriptors", "40", LIGHT["orange"]),
        ("Fingerprint view", "1024 Morgan count positions", "1041", LIGHT["green"]))
for k, (name, block, ncol, fc) in enumerate(rows):
    y = 3.0 - k * 0.95
    box(ax, 0.35, y, 2.35, 0.72, name, fc=fc, fs=8.1)
    box(ax, 2.85, y, 4.6, 0.72, block + " + 17", fc="white", fs=7.9)
    ax.text(9.65, y + 0.36, f"{ncol} columns", fontsize=8.0, va="center", ha="right", fontweight="bold")
ax.text(5.0, 0.42, "+ 17 = the 13 surfactant counts and 4 class indicators shared by every view", fontsize=7.6, ha="center", va="center", style="italic")

# (b) the eight members
ax = axes[0, 1]; frame(ax, "b", "Eight members, refitted in every training fold")
box(ax, 0.4, 1.35, 4.45, 3.65, "", fc=LIGHT["blue"], ec="none")
ax.text(2.62, 4.72, "Tree members", fontsize=8.6, ha="center", va="center", fontweight="bold")
for k, (num, lab) in enumerate((("1", "XGBoost\nRDKit view"), ("2", "XGBoost\nphysical view"), ("3", "Extra trees\nphysical view"), ("4", "CatBoost\nphysical view"))):
    xx, yy = 0.6 + (k % 2) * 2.12, 3.25 - (k // 2) * 1.6
    box(ax, xx, yy, 1.95, 1.2, "", fc="white", r=0.12)
    ax.text(xx + 0.22, yy + 0.98, num, fontsize=9, fontweight="bold", va="center", color=OK["blue"])
    ax.text(xx + 1.05, yy + 0.5, lab, fontsize=7.6, ha="center", va="center", linespacing=1.1)
box(ax, 5.1, 2.5, 4.5, 2.5, "", fc=LIGHT["orange"], ec="none")
ax.text(7.35, 4.72, "Ridge–tree hybrids", fontsize=8.6, ha="center", va="center", fontweight="bold")
box(ax, 5.3, 2.7, 4.1, 1.7, "", fc="white", r=0.12)
ax.text(5.52, 4.18, "5–7", fontsize=9, fontweight="bold", va="center", color="#B35A00")
ax.text(7.35, 3.45, "ridge on the physical view,\nthen XGBoost, extra trees or\nCatBoost on the ridge residual", fontsize=7.6, ha="center", va="center", linespacing=1.12)
box(ax, 5.1, 1.35, 4.5, 0.95, "", fc=LIGHT["green"], ec="none")
ax.text(5.32, 1.82, "8", fontsize=9, fontweight="bold", va="center", color=OK["green"])
ax.text(7.5, 1.82, "XGBoost, fingerprint view", fontsize=7.8, ha="center", va="center")
ax.text(5.0, 0.62, "Imputation, filtering, selection and tuning use the training rows only", fontsize=7.6, ha="center", va="center", style="italic")

# (c) the family gate
ax = axes[1, 0]; frame(ax, "c", "Family gate")
from matplotlib.patches import Polygon
ax.add_patch(Polygon([[5.0, 5.15], [7.0, 4.05], [5.0, 2.95], [3.0, 4.05]], closed=True, fc=LIGHT["grey"], ec=INK, lw=0.8))
ax.text(5.0, 4.05, "head-group family\nof the molecule\nin the training set?", fontsize=7.6, ha="center", va="center", linespacing=1.1)
arrow(ax, (3.0, 4.05), (2.15, 4.05)); arrow(ax, (2.15, 4.05), (2.15, 2.45))
arrow(ax, (7.0, 4.05), (7.85, 4.05)); arrow(ax, (7.85, 4.05), (7.85, 2.45))
ax.text(2.55, 4.22, "yes", fontsize=8, ha="center"); ax.text(7.45, 4.22, "no", fontsize=8, ha="center")
box(ax, 0.4, 1.2, 3.5, 1.2, "average members 1–8\n(full ensemble)", fc=LIGHT["blue"], fs=8.0)
box(ax, 6.1, 1.2, 3.5, 1.2, "average members 1–4\n(base members)", fc=LIGHT["orange"], fs=8.0)
ax.text(5.0, 0.55, "Either branch gives the gated prediction", fontsize=7.6, ha="center", va="center", style="italic")

# (d) the series anchor
ax = axes[1, 1]; frame(ax, "d", "Series anchor")
surfactant(ax, 0.95, 4.35, n_zig=3, head="circle", color=OK["blue"], size=0.25, step=0.3)
ax.text(1.55, 3.75, "relative $j$ (training)\nmeasured $C_{c,j}$", fontsize=7.6, ha="center", va="top", linespacing=1.1)
surfactant(ax, 6.35, 4.35, n_zig=5, head="circle", color=OK["blue"], size=0.25, step=0.3, ec=OK["red"])
ax.text(7.3, 3.75, "target $i$ (same series)\n$C_{c,i}$ not used", fontsize=7.6, ha="center", va="top", linespacing=1.1)
arrow(ax, (3.0, 4.35), (5.85, 4.35), color=OK["red"], lw=1.1)
ax.text(4.42, 4.55, "increment $\\mathbf{w}^{\\mathsf{T}}(\\mathbf{z}_i - \\mathbf{z}_j)$", fontsize=7.8, ha="center", va="bottom", color="#9C3D00")
box(ax, 0.4, 1.85, 9.2, 0.82, "anchor estimate $=\\; C_{c,j} + \\mathbf{w}^{\\mathsf{T}}(\\mathbf{z}_i - \\mathbf{z}_j)$, averaged over relatives (eq 5)",
    fc=LIGHT["red"], fs=7.9)
box(ax, 0.4, 0.62, 9.2, 0.92, "$C_{c,i} = (1-\\lambda)\\,$gated prediction$\\, + \\,\\lambda\\,$anchor estimate;  $\\lambda$ from inner CV (eq 6)",
    fc=LIGHT["grey"], fs=7.5)
fig.savefig(OUT / "Figure_2.png", bbox_inches="tight", pad_inches=0.02)
print("ok")
