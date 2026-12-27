"""Figure 11: using a predicted Cc in formulation work (proposed workflow, schematic).
Wording, branched-tail icon and vial colours follow the authors' last edit (Figure_9.jpg, 21 Nov 2026); two fixes:
the missing space in "regime-specific 90% intervals", and the dotted guide no longer runs through the Regime B label.
Usage: python fig11.py <out_dir>"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
from style import OK, COL2
from schem import frame, box, arrow, surfactant, LIGHT, INK
from matplotlib.patches import FancyBboxPatch, Rectangle, Circle
import matplotlib.pyplot as plt

OUT = Path(sys.argv[1]); STEM = sys.argv[2] if len(sys.argv) > 2 else "Figure_11"
GOLD = "#C98A00"
fig, axes = plt.subplots(2, 2, figsize=(COL2, 4.62))
fig.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.005, wspace=0.03, hspace=0.04)

# (a) series offset for a new head group
ax = axes[0, 0]; frame(ax, "a", "Series offset for a new head group")
x0, y0 = 1.3, 0.95
arrow(ax, (x0, y0), (9.3, y0), lw=0.9, ms=8); arrow(ax, (x0, y0), (x0, 5.0), lw=0.9, ms=8)
ax.text(5.3, 0.45, "series member (tail length)", fontsize=7.8, ha="center"); ax.text(0.75, 3.0, "$C_c$", fontsize=9, ha="center", rotation=90, va="center")
xs = np.array([2.2, 3.6, 5.0, 6.4, 7.8]); meas = 2.05 + 0.33 * (xs - 2.2); pred = meas - 1.15 + np.array([0.12, -0.10, 0.05, 0.16, -0.08])
ax.plot(xs, meas, "-", color=OK["blue"], lw=1.0); ax.plot(xs, meas, "o", color=OK["blue"], ms=5.5)
ax.plot(xs, pred, "--", color=OK["red"], lw=1.0); ax.plot(xs, pred, "s", color=OK["red"], ms=5)
for x, a, b in zip(xs[[1, 3]], meas[[1, 3]], pred[[1, 3]]):
    arrow(ax, (x, b + 0.08), (x, a - 0.12), style="<|-|>", ms=6, lw=0.8, color="#555555")
ax.text(8.0, meas[-1] + 0.25, "measured", fontsize=7.8, color=OK["blue"], ha="center")
ax.text(8.0, pred[-1] - 0.42, "predicted", fontsize=7.8, color=OK["red"], ha="center")
ax.text(7.0, 1.4, "offset shared by the series", fontsize=7.6, ha="center", color="#444444")

# (b) check series coverage
ax = axes[0, 1]; frame(ax, "b", "Is a member of the same series measured?")
for k, n in enumerate((2, 3, 4, 5)):
    ec = OK["red"] if k == 1 else None
    surfactant(ax, 0.75 + k * 1.75, 4.55, n_zig=n, head="circle", color=OK["blue"], size=0.2, step=0.2, amp=0.1, lw=0.9, ec=ec)
ax.add_patch(FancyBboxPatch((2.25, 4.15), 1.6, 0.8, boxstyle="round,pad=0,rounding_size=0.1", fc="none", ec=OK["red"], lw=1.0))
ax.text(3.05, 4.05, "measured", fontsize=7.4, ha="center", va="top", color="#9C3D00")
ax.plot([0.45, 0.45, 6.95, 6.95], [3.62, 3.48, 3.48, 3.62], color="#555555", lw=0.8)
ax.text(3.7, 3.22, "same structural series", fontsize=7.6, ha="center", va="center")
# same head, branched tail (another series): the tail crosses itself in an X
hx, hy = 7.9, 3.55
ax.add_patch(Circle((hx, hy), 0.2, fc=OK["blue"], ec=OK["blue"], lw=0.8, zorder=3))
kw = dict(color=INK, lw=0.9, solid_capstyle="round", solid_joinstyle="round", zorder=2)
ax.plot([8.1, 8.2, 8.3, 8.53], [3.55, 3.65, 3.45, 3.9], **kw)
ax.plot([8.27, 8.5, 8.6, 8.7], [3.9, 3.45, 3.65, 3.45], **kw)
ax.text(8.5, 3.12, "same head,\nother series:\ndoes not count", fontsize=7.0, ha="center", va="top", color="#666666", linespacing=1.05)
box(ax, 0.4, 1.55, 3.3, 0.9, "yes: anchored estimate", fc=LIGHT["blue"], fs=7.9)
box(ax, 0.4, 0.45, 3.3, 0.9, "no: gated estimate", fc=LIGHT["orange"], fs=7.9)
ax.text(3.95, 2.0, "Series represented in training (Regime A)", fontsize=7.6, va="center")
ax.text(3.95, 0.9, "larger error (Regime B)", fontsize=7.6, va="center")

# (c) center the first scan
ax = axes[1, 0]; frame(ax, "c", "Center the first scan on the predicted optimum")
arrow(ax, (0.6, 2.2), (9.4, 2.2), lw=0.9, ms=8); ax.text(9.4, 1.82, "salinity or temperature", fontsize=7.6, ha="right", va="top")
ax.plot([5.0], [2.2], "o", color=OK["green"], ms=8, zorder=4); ax.text(5.0, 1.82, "predicted optimum", fontsize=7.6, ha="center", va="top", color="#006B4E")
for half, yy, col, lab in ((1.2, 3.75, OK["blue"], "Series represented in training (Regime A): ±1.2"),
                           (2.8, 2.85, GOLD, "Head-group cluster held out (Regime B): ±2.8")):
    xl, xr = 5.0 - half * 1.45, 5.0 + half * 1.45
    ax.plot([xl, xr], [yy, yy], color=col, lw=2.2, solid_capstyle="butt")
    ax.plot([xl] * 2, [yy - 0.15, yy + 0.15], color=col, lw=1.2); ax.plot([xr] * 2, [yy - 0.15, yy + 0.15], color=col, lw=1.2)
    ax.text(xl, yy + 0.22, lab, fontsize=7.4, ha="left", va="bottom", color=col)
# dotted guide from the optimum to the narrow scan, broken where it would cross the Regime B label
for ya, yb in ((2.3, 2.85), (3.47, 3.75)):
    ax.plot([5.0, 5.0], [ya, yb], color=OK["green"], lw=0.8, ls=":")
ax.text(5.0, 0.62, "oil and other conditions fixed; widths are the regime-specific 90% intervals", fontsize=7.5, ha="center", style="italic")

# (d) confirm phase behavior
ax = axes[1, 1]; frame(ax, "d", "Confirm the phase behavior experimentally")
WAT, OIL, MID = "#7CC5F2", "#F4C22D", "#19A38C"
for k, (lab, layers) in enumerate((("Winsor I", [(0.0, 0.55, MID), (0.55, 1.0, OIL)]), ("Winsor III", [(0.0, 0.33, WAT), (0.33, 0.66, MID), (0.66, 1.0, OIL)]),
                                   ("Winsor II", [(0.0, 0.45, WAT), (0.45, 1.0, MID)]))):
    xc = 2.0 + k * 3.0; bx, bw, by, bh = xc - 0.55, 1.1, 1.5, 2.6
    for a, b, c in layers:
        ax.add_patch(Rectangle((bx, by + a * bh), bw, (b - a) * bh, fc=c, ec="none"))
    ax.add_patch(FancyBboxPatch((bx, by), bw, bh, boxstyle="round,pad=0,rounding_size=0.12", fc="none", ec=INK, lw=1.0))
    ax.add_patch(Rectangle((bx + 0.1, by + bh), bw - 0.2, 0.3, fc=INK, ec="none"))
    ax.text(xc, 1.1, lab, fontsize=7.9, ha="center", va="center")
arrow(ax, (1.2, 0.55), (8.8, 0.55), lw=0.8, ms=7); ax.text(5.0, 0.22, "increasing HLD along the scan", fontsize=7.4, ha="center", va="center")
ax.text(5.0, 4.95, "measure, then refine the estimate", fontsize=7.6, ha="center", style="italic")
for ext, kw in (("png", {"dpi": 300}), ("tif", {"dpi": 650, "pil_kwargs": {"compression": "tiff_lzw"}}), ("jpg", {"dpi": 650, "pil_kwargs": {"quality": 95}})):
    fig.savefig(OUT / f"{STEM}.{ext}", bbox_inches="tight", pad_inches=0.02, **kw)
print("ok")
