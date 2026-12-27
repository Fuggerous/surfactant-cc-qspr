"""Common figure style: 190 mm double-column width, serif, Okabe-Ito colours, 650 dpi."""
import matplotlib as mpl
mpl.use("Agg")
mpl.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"], "mathtext.fontset": "stix",
                     "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 7.8, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
                     "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
                     "legend.frameon": False, "lines.linewidth": 1.0, "lines.markersize": 4, "savefig.dpi": 650, "savefig.bbox": "tight",
                     "savefig.pad_inches": 0.03, "pdf.fonttype": 42})
OK = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "red": "#D55E00", "sky": "#56B4E9", "purple": "#CC79A7", "grey": "#7F7F7F", "black": "#000000"}
COL2 = 7.48   # 190 mm
COL1 = 3.54   # 90 mm


def panel(ax, letter, x=-0.14, y=1.03, **kw):
    ax.text(x, y, f"({letter})", transform=ax.transAxes, fontsize=10.5, fontweight="bold", va="bottom", ha="left", **kw)
