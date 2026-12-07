"""Plot the synthetic defect controls without implying a de-pinning barrier."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from research_palette import apply_mpl


def plot(data, output, theme="dark"):
    t = apply_mpl(theme)
    hard_color, soft_color, control = t["collapse"], t["escape"], t["muted"]
    ink = t["ink"]
    clean, soft, hard = (next(c for c in data["cases"] if c["delta_K_peak_meV"] == a)
                          for a in (0, -.25, .25))
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.8, 5.1),
                                gridspec_kw={"width_ratios": [1.15, 1]})
    fig.patch.set_facecolor(t["bg"])
    x = np.asarray(data["translation_nm"])
    for a in (ax, bx):
        a.set_facecolor(t["panel"])
        a.grid(axis="y", color=t["grid"], lw=.7)
        a.set_axisbelow(True)
        a.spines[["top", "right"]].set_visible(False)
        a.spines[["bottom", "left"]].set_color(t["axis"])
        a.tick_params(colors=ink, labelsize=10, length=0, pad=5)
    ax.plot(x, hard["rigid_excess_meV"], "-o", color=hard_color, ms=2, label="Harder patch")
    ax.plot(x, clean["rigid_excess_meV"], ls="--", color=control, label="Clean control")
    ax.plot(x, soft["rigid_excess_meV"], "--s", color=soft_color, ms=2, label="Softer patch")
    y = soft["relaxed"][0]["excess_vs_clean_skyrmion_meV"]
    ax.scatter([0], [y], color=soft_color, marker="*", s=120, zorder=5)
    ax.annotate("Relaxed pinned state", (0, y), xytext=(1.0, -10.3),
                arrowprops={"arrowstyle": "-", "color": soft_color}, fontsize=9, color=soft_color)
    ax.set(xlabel="Rigid core offset (nm)", ylabel="Energy shift (meV)", ylim=(-12.3, 12.3))
    ax.legend(loc="upper right", frameon=False, fontsize=9)
    ax.set_title("a   Position: a soft patch attracts the texture", loc="left", color=ink,
                 fontweight="bold", fontsize=11)
    for level, case, color in ((1, soft, soft_color), (0, clean, control)):
        low, high = case["field_continuation"]["bracket_T"]
        bx.hlines(level, low, high, color=color, lw=4)
        bx.scatter([low], [level], color=color, marker="o", s=30, zorder=3)
        bx.scatter([high], [level], facecolors=t["panel"], edgecolors=color, marker="o", s=30, zorder=3)
        bx.annotate(f"{low:.2f} to {high:.2f} T", ((low+high)/2, level),
                    xytext=(0, 13), textcoords="offset points", ha="center", color=color, fontsize=10)
    bx.set(xlabel="Perpendicular field (T)", yticks=[0, 1], yticklabels=["Clean", "Softer patch"],
           ylim=(-.55, 1.7), xlim=(8.25, 9.4))
    bx.text(.5, .045, "● retained     ○ uniform after relaxation", ha="center", va="bottom",
            transform=bx.transAxes, fontsize=8.5, color=ink)
    bx.set_title("b   Charge: the loss bracket moves", loc="left", color=ink, fontweight="bold", fontsize=11)
    fig.suptitle("Pinning position and resisting collapse are different tests", x=.08, y=.97,
                 ha="left", color=ink, fontsize=22, fontweight="bold")
    fig.text(.08, .885, "Synthetic anisotropy control · periodic triangular lattice · zero temperature",
             fontsize=10, color=control)
    fig.subplots_adjust(left=.085, right=.985, top=.75, bottom=.15, wspace=.35)
    fig.savefig(output, dpi=300, facecolor=t["bg"])
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--theme", choices=("dark", "light"), default="dark")
    args = p.parse_args()
    plot(json.loads(args.data.read_text()), args.output, args.theme)
