# Replaces text labels in raster figure panels (OCR boxes, same font and baseline). Set M and S below to the unpacked document media folders.
"""Relabel raster figure panels drawn by notebook 63Case4_24 (figure numbers below follow the manuscript draft in which the labels were changed;
see README, "Figures").  Usage: python relabel_all.py <out_dir>"""
import sys
from pathlib import Path
from PIL import Image
sys.path.insert(0, str(Path(__file__).parent))
import relabel as R

OUT = Path(sys.argv[1]); M = Path("<path to the word/media folder of the unpacked V14 manuscript>")
S = Path("<path to the word/media folder of the unpacked V14 SI>")


def load(p):
    return Image.open(p).convert("RGB")


def save(im, name):
    im.save(OUT / f"{name}.png", dpi=(650, 650)); print("saved", name, im.size)


# ---------------- Figure 1: the PO label in (d)
im = load(M / "image1.png")
R.replace(im, "C10-(PO4)-SO4Na", "C10-(PO)4-SO4Na", align="right")
save(im, "Figure_1")

# ---------------- Figure 3 (b, c): serif panel letters and regime names in the legend
im = load(M / "image4.png")
R.replace(im, "(b)", "(b)", style="bold", exact_box=(25, 20, 165, 130), color=(0, 0, 0))
R.replace(im, "(c)", "(c)", style="bold", exact_box=(2400, 20, 2535, 130), color=(0, 0, 0))
R.replace(im, "A: coverage test (all splits), n = 1190", "Regime A, all splits (n = 1190)", box=(2850, 160, 4000, 235))
R.replace(im, "B: new head-group group, n = 165", "Regime B (n = 165)", box=(2850, 240, 4000, 315))
R.replace(im, "External (Table 9, laboratory), n = 14", "External molecules of [22] (n = 14)", box=(2900, 320, 4000, 395))
save(im, "Figure_3bc")

# ---------------- Figure 5: panel titles and legends
im = load(M / "image6.png")
R.replace(im, "Test, coverage design (repeats 5–9)", "Regime A, confirmation repeats 5–9", phrase="Test, coverage design (repeats 5-9)", box=(1850, 70, 3000, 170))
R.replace(im, "New head-group group (leave-one-group-out)", "Regime B, held-out head-group clusters", box=(3400, 70, 4870, 170))
R.replace(im, "A: series relative (ρ = −0.32)", "Regime A (ρ = −0.32)", exact_box=(828, 2050, 1490, 2126))
R.replace(im, "B: new head group (ρ = −0.10)", "Regime B (ρ = −0.10)", phrase="B: new head group (p = -0.10)", box=(800, 2130, 1600, 2210))
R.replace(im, "A, repeats 5–9", "Regime A, confirmation", phrase="A, repeats 5-9", box=(2100, 2050, 2600, 2125))
R.replace(im, "B, cross-conformal", "Regime B, cross-conformal", box=(2100, 2125, 2700, 2205))
# (f) legend "A", "B": the longer names do not fit between the patches, so the legend row is redrawn
from PIL import ImageDraw
(ax0, ay0, ax1, ay1), bg = R.ink_bbox(im, (4120, 2050, 4190, 2115))
font = R.fit_font("A", ax1 - ax0, "regular"); oa = R.text_ink("A", font)
blue = im.getpixel((3990, 2082)); orange = im.getpixel((4330, 2082))
d = ImageDraw.Draw(im); d.rectangle([3940, 2050, 4760, 2118], fill=(255, 255, 255))
x = 3760; base_y = ay0 - oa[1]
for col, lab in ((blue, "Regime A"), (orange, "Regime B")):
    d.rectangle([x, 2062, x + 114, 2102], fill=col); x += 114 + 46
    nx0, _, nx1, _ = R.text_ink(lab, font); d.text((x - nx0, base_y), lab, font=font, fill=(0, 0, 0)); x += nx1 - nx0 + 90
R.LOG.append(("A / B legend", "Regime A / Regime B", font.size, None))
save(im, "Figure_5")

# ---------------- Figure 7: descriptor blocks, regimes, panel titles
im = load(M / "image8.png")
R.replace(im, "Surfactant descriptors (S_)", "Surfactant counts", align="right", box=(2900, 310, 3730, 410))
R.replace(im, "Head/tail descriptors (H_)", "Head–tail descriptors", align="right", box=(2900, 740, 3730, 840))
R.replace(im, "New head group (out of sample)", "Regime B, held-out clusters", box=(1900, 2670, 3000, 2780))
R.replace(im, "Final model (in sample)", "Full-data model (in sample)", box=(3550, 2670, 4400, 2780))
R.replace(im, "New head group", "Regime B", align="center", box=(380, 4170, 900, 4270))
R.replace(im, "Coverage test", "Regime A", align="center", box=(1050, 4170, 1490, 4270))
save(im, "Figure_7")

# ---------------- Figure 8: regime title and legend
im = load(M / "image9.png")
R.replace(im, "Regime B: new head-group group", "Regime B: held-out head-group clusters", box=(1840, 55, 3000, 150))
R.replace(im, "MVH8 + anchor, regime A", "Adopted model, Regime A", box=(300, 1460, 1030, 1550))
R.replace(im, "MVH8 + anchor, regime B", "Adopted model, Regime B", box=(1290, 1460, 2010, 1550))
save(im, "Figure_8")

# ---------------- Figure 9: capital R in the regime tags
im = load(M / "image10.png")
for box in ((640, 0, 1100, 95), (3300, 0, 3900, 95), (1250, 1410, 1750, 1510), (3650, 1410, 4200, 1510)):
    t = "[regime B]" if box[1] == 0 else "[regime A]"
    R.replace(im, t, t.replace("regime", "Regime"), box=box)
save(im, "Figure_9")

# ---------------- SI Figure S1: regime names and spelling
im = load(S / "image1.png")
R.replace(im, "(coverage test)", "(Regime A)", exact_box=(915, 1500, 1405, 1600))
R.replace(im, "coverage test", "Regime A", exact_box=(3775, 192, 4100, 252))
R.replace(im, "leave-one-group-out", "Regime B", box=(3600, 265, 4300, 345))
rot = im.rotate(-90, expand=True)                 # the y label of (b) is vertical: rotate, relabel, rotate back
w = rot.size[0]
R.replace(rot, "Standardised", "Standardized", box=(0, 0, w, rot.size[1]))
im = rot.rotate(90, expand=True)
save(im, "Figure_S1")

# ---------------- SI Figure S2: model names and regimes
im = load(S / "image2.png")
R.replace(im, "current (Q0 / Q2)", "adopted model", phrase="current (QO /Q2)", box=(930, 240, 1500, 320))
R.replace(im, "imposed increments (Q5 / Q6)", "fixed-increment model", box=(930, 320, 1760, 400))
R.replace(im, "New head group, measured pairs", "Regime B, measured pairs", box=(3580, 80, 4650, 180))
R.replace(im, "New head group", "Regime B", box=(2150, 80, 2700, 180))
R.replace(im, "current model (Q0)", "adopted model", phrase="current model (QO)", box=(3790, 480, 4300, 565))
R.replace(im, "New head", "Regime B", align="center", box=(360, 1590, 700, 1675))
R.replace(im, "group", "clusters", align="center", box=(420, 1680, 640, 1765))
R.replace(im, "Coverage", "Regime A", align="center", box=(1080, 1595, 1385, 1685))
R.replace(im, "Coverage", "Regime A", align="center", box=(1430, 1595, 1735, 1685))
R.replace(im, "New", "Family", align="center", box=(790, 1595, 970, 1670))
R.replace(im, "family", "holdout", align="center", box=(770, 1675, 990, 1765))
save(im, "Figure_S2")
for l in R.LOG: print(l)
