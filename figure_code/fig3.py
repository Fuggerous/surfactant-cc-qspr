"""Figure 3: (a) the two validation regimes; (b) head-group map; (c) similarity to the closest training molecule.
Panel a is drawn in code. Panels b and c use Figure_3bc_data.npz: the head-group MDS coordinates, cluster labels and
nearest-training Tanimoto similarities computed in the publication pipeline (notebook 63Case4_24, cells A7 and C2; same data and seed).
The legend of panel c names the external set without a reference number, so the figure does not depend on the reference order;
pass a label (for example "ref 25") as the third argument to add one.
Usage: python fig3.py <out_dir> <Figure_3bc_data.npz> [reference label]"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from style import OK, COL2
from schem import box, surfactant, LIGHT, INK
from matplotlib.patches import FancyBboxPatch, Polygon
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

OUT, NPZ = Path(sys.argv[1]), sys.argv[2]; REF = sys.argv[3] if len(sys.argv) > 3 else ""
DPI = 650

# ------------------------------------------------------------------ (a) validation regimes
fig, ax = plt.subplots(figsize=(COL2, 2.55)); fig.subplots_adjust(0, 0, 1, 1)
ax.set_xlim(0, 20); ax.set_ylim(0, 6.25); ax.set_aspect("equal"); ax.axis("off")
ax.text(0.15, 6.2, "(a)", fontsize=10.5, fontweight="bold", va="top")
H = {"s": ("circle", OK["blue"]), "t": ("triangle", OK["green"]), "q": ("square", OK["orange"])}


def mol(x, y, kind, n, **kw):
    head, col = H[kind]; return surfactant(ax, x, y, n_zig=n, head=head, color=col, size=0.2, step=0.26, amp=0.11, lw=1.0, **kw)


for x0, title, sub in ((0.6, "Regime A: series coverage", "each test molecule keeps a measured member of its series in training"),
                       (10.4, "Regime B: cluster holdout", "a whole head-group cluster, with all its series members, is held out")):
    ax.add_patch(FancyBboxPatch((x0, 0.75), 9.0, 5.1, boxstyle="round,pad=0,rounding_size=0.25", fc="white", ec="#9A9A9A", lw=0.8))
    ax.text(x0 + 4.5, 5.45, title, fontsize=9.5, ha="center", va="center")
    box(ax, x0 + 0.3, 1.6, 4.0, 3.4, "", fc=LIGHT["blue"], ec="none"); ax.text(x0 + 2.3, 4.7, "Training", fontsize=8.6, ha="center", fontweight="bold")
    box(ax, x0 + 4.75, 1.6, 4.0, 3.4, "", fc=LIGHT["orange"], ec="none"); ax.text(x0 + 6.75, 4.7, "Test", fontsize=8.6, ha="center", fontweight="bold")
    ax.text(x0 + 4.5, 1.12, sub, fontsize=7.6, ha="center", va="center", style="italic")
mol(1.3, 3.95, "s", 3); mol(1.3, 3.3, "s", 5); mol(1.3, 2.55, "t", 4); mol(1.3, 1.95, "q", 3)
mol(5.75, 3.95, "s", 4); mol(5.75, 2.55, "t", 6)
GREY_A = "#767171"
for y in (3.95, 2.55):                                 # training member -> test member of the same series: dashed shaft, solid head, soft shadow
    ax.plot([4.6, 5.17], [y, y], color=GREY_A, lw=2.0, dashes=(1.95, 1.0), solid_capstyle="butt", dash_capstyle="butt", zorder=4,
            path_effects=[pe.SimpleLineShadow(offset=(0.8, -0.9), shadow_color="#000000", alpha=0.12), pe.Normal()])
    ax.add_patch(Polygon([(5.17, y + 0.13), (5.42, y), (5.17, y - 0.13)], closed=True, fc=GREY_A, ec="none", zorder=4,
                         path_effects=[pe.SimplePatchShadow(offset=(0.8, -0.9), shadow_rgbFace="#000000", alpha=0.12), pe.Normal()]))
ax.text(7.95, 3.25, "same series\nin training", fontsize=7.4, ha="center", va="center", color="#555555")
mol(11.1, 3.95, "s", 3); mol(11.1, 3.3, "s", 5); mol(11.1, 2.55, "t", 4); mol(11.1, 1.95, "t", 6)
ax.add_patch(FancyBboxPatch((15.4, 1.82), 3.6, 2.55, boxstyle="round,pad=0,rounding_size=0.15", fc="none", ec=OK["red"], lw=1.0, ls="--"))
mol(15.75, 3.95, "q", 3); mol(15.75, 3.3, "q", 4); mol(15.75, 2.6, "q", 6)
ax.text(17.2, 2.05, "held-out cluster", fontsize=7.4, ha="center", va="center", color="#9C3D00")
ax.text(10.0, 0.32, "In both regimes, tuning and selection use the training folds only; head shape = head group, tail length = series member",
        fontsize=7.6, ha="center", va="center")
fig.savefig(OUT / "Figure_3a.png", dpi=DPI, bbox_inches="tight", pad_inches=0.02); plt.close(fig)

# ------------------------------------------------------------------ (b, c) from the saved pipeline arrays
d = np.load(NPZ); SIM_COV, SIM_LG, SIM_EXT, SG, E2 = d["SIM_COV"], d["SIM_LG"], d["SIM_EXT"], d["SG"], d["E2"]
GROUP_COL = dict(zip(sorted(set(SG)), [OK[k] for k in ("green", "blue", "orange", "sky", "red", "purple", "grey")]))
fig, axes = plt.subplots(1, 2, figsize=(COL2, 2.62), layout="constrained")
ax = axes[0]
for g in sorted(set(SG)):
    m = SG == g; ax.scatter(E2[m, 0], E2[m, 1], s=9, color=GROUP_COL[g], lw=0, alpha=0.85)
    cx, cy = np.median(E2[m], 0)
    ax.annotate(f"G{g}", (cx, cy), xytext=(8, 8), textcoords="offset points", fontsize=7.5, fontweight="bold", color=GROUP_COL[g],
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec=GROUP_COL[g], lw=0.6, alpha=0.85))
ax.set_xlabel("MDS 1 (Jaccard distance of head-group bits)"); ax.set_ylabel("MDS 2"); ax.set_xticks([]); ax.set_yticks([])
ax.tick_params(top=False, right=False)
ax.text(-0.17, 1.02, "(b)", transform=ax.transAxes, fontsize=10.5, fontweight="bold", va="bottom")
ax = axes[1]
for v, lab_, col, ls in ((SIM_COV, "Regime A, all splits", OK["blue"], "-"), (SIM_LG, "Regime B", OK["red"], "-"),
                         (SIM_EXT, f"External molecules of {REF}" if REF else "External molecules", OK["black"], "--")):
    s_ = np.sort(v); ax.step(s_, np.arange(1, len(s_) + 1) / len(s_), where="post", color=col, ls=ls, lw=1.1, label=f"{lab_} (n = {len(v)})")
ax.set_xlabel("Similarity to the closest training molecule (Tanimoto)"); ax.set_ylabel("Cumulative share"); ax.set_xlim(0, 1.0)
ax.legend(loc="upper left", fontsize=6.8)
ax.text(-0.17, 1.02, "(c)", transform=ax.transAxes, fontsize=10.5, fontweight="bold", va="bottom")
fig.savefig(OUT / "Figure_3bc.png", dpi=DPI); plt.close(fig)

# ------------------------------------------------------------------ stack a over b-c at one width
if not (OUT / "Figure_3a.png").exists(): sys.exit(0)
A, B = Image.open(OUT / "Figure_3a.png").convert("RGB"), Image.open(OUT / "Figure_3bc.png").convert("RGB")
Wd = max(A.width, B.width); gap = int(0.06 * DPI)
C = Image.new("RGB", (Wd, A.height + gap + B.height), "white")
C.paste(A, ((Wd - A.width) // 2, 0)); C.paste(B, ((Wd - B.width) // 2, A.height + gap))
C.save(OUT / "Figure_3.tif", dpi=(DPI, DPI), compression="tiff_lzw"); C.save(OUT / "Figure_3.jpg", dpi=(DPI, DPI), quality=95)
C.resize((Wd * 300 // DPI, C.height * 300 // DPI), Image.LANCZOS).save(OUT / "Figure_3.png", dpi=(300, 300))
print("ok", C.size, [round(v / DPI, 2) for v in C.size])
