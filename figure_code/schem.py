"""Drawing helpers for the schematic figures (vector, serif, Okabe-Ito colours)."""
import numpy as np
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Rectangle, Polygon, RegularPolygon
from style import OK

LIGHT = {"blue": "#D6E8F5", "orange": "#FBE6C8", "green": "#D3EFE6", "red": "#F6DCCB", "grey": "#ECECEC", "sky": "#DDF0FB"}
INK = "#1A1A1A"


def frame(ax, letter, title, w=10, h=6):
    ax.set_xlim(0, w); ax.set_ylim(0, h); ax.set_aspect("equal"); ax.axis("off")
    ax.add_patch(FancyBboxPatch((0.05, 0.05), w - 0.1, h - 0.1, boxstyle="round,pad=0,rounding_size=0.25", fc="white", ec="#9A9A9A", lw=0.8))
    ax.text(0.3, h - 0.32, f"({letter})", fontsize=10.5, fontweight="bold", va="top", ha="left")
    ax.text(1.05, h - 0.34, title, fontsize=9.5, va="top", ha="left")


def box(ax, x, y, w, h, text="", fc=LIGHT["grey"], ec=INK, fs=8.2, lw=0.8, ha="center", weight="normal", r=0.15, tc=INK):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))
    if text:
        tx = x + w / 2 if ha == "center" else x + 0.15
        ax.text(tx, y + h / 2, text, fontsize=fs, ha=ha, va="center", fontweight=weight, color=tc, linespacing=1.15)


def arrow(ax, p0, p1, color=INK, lw=1.0, style="-|>", ms=9, ls="-", rad=0.0):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=ms, color=color, lw=lw, linestyle=ls,
                                 connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0))


def surfactant(ax, x, y, n_zig=4, head="circle", color=OK["blue"], size=0.28, step=0.28, amp=0.13, lw=1.1, direction=1, tail_color=INK, ec=None):
    """head at (x, y), zigzag tail to the right (direction=1) or left (-1)"""
    if head == "circle":
        ax.add_patch(Circle((x, y), size, fc=color, ec=ec or color, lw=0.8, zorder=3))
    elif head == "square":
        ax.add_patch(Rectangle((x - size, y - size), 2 * size, 2 * size, fc=color, ec=ec or color, lw=0.8, zorder=3))
    elif head == "diamond":
        ax.add_patch(RegularPolygon((x, y), 4, radius=size * 1.3, orientation=0, fc=color, ec=ec or color, lw=0.8, zorder=3))
    elif head == "triangle":
        ax.add_patch(RegularPolygon((x, y), 3, radius=size * 1.3, orientation=np.pi / 2 * direction, fc=color, ec=ec or color, lw=0.8, zorder=3))
    xs = x + direction * (size + np.arange(2 * n_zig + 1) * step / 2)
    ys = y + np.array([0 if k == 0 else (amp if k % 2 else -amp) for k in range(2 * n_zig + 1)])
    ax.plot(xs, ys, color=tail_color, lw=lw, solid_capstyle="round", solid_joinstyle="round", zorder=2)
    return xs[-1]
