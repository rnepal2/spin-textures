"""Plot the synthetic defect controls without implying a de-pinning barrier."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

PLUM = "#7b3d91"
GOLD = "#a96915"
SLATE = "#456077"
INK = "#182936"


def plot(data, output):
    clean, soft, hard = (next(c for c in data["cases"] if c["delta_K_peak_meV"] == a)
                          for a in (0, -.25, .25))
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.2, 4.5), dpi=220,
                                gridspec_kw={"width_ratios": [1.15, 1]})
    fig.patch.set_facecolor("#f7f5f1")
    x = np.asarray(data["translation_nm"])
    for a in (ax, bx):
        a.set_facecolor("#f7f5f1")
        a.spines[["top", "right"]].set_visible(False)
        a.spines[["bottom", "left"]].set_color("#8d9599")
        a.tick_params(colors=INK, labelsize=10)
    ax.plot(x, hard["rigid_excess_meV"], "-o", color=GOLD, ms=2, label="Harder patch")
    ax.plot(x, clean["rigid_excess_meV"], ls="--", color=SLATE, label="Clean control")
    ax.plot(x, soft["rigid_excess_meV"], "-o", color=PLUM, ms=2, label="Softer patch")
    y = soft["relaxed"][0]["excess_vs_clean_skyrmion_meV"]
    ax.scatter([0], [y], color=PLUM, marker="*", s=120, zorder=5)
    ax.annotate("Relaxed pinned state", (0, y), xytext=(1.0, -10.3),
                arrowprops={"arrowstyle": "-", "color": PLUM}, fontsize=9, color=PLUM)
    ax.set(xlabel="Rigid core offset (nm)", ylabel="Energy shift (meV)", ylim=(-12.3, 12.3))
    ax.legend(loc="upper right", frameon=False, fontsize=9)
    ax.set_title("Position: a soft patch attracts the texture", loc="left", color=INK,
                 fontweight="bold", fontsize=11)
    for level, case, color in ((1, soft, PLUM), (0, clean, SLATE)):
        low, high = case["field_continuation"]["bracket_T"]
        bx.hlines(level, low, high, color=color, lw=4)
        bx.scatter([low], [level], color=color, marker="o", s=30, zorder=3)
        bx.scatter([high], [level], facecolors="#f7f5f1", edgecolors=color, marker="o", s=30, zorder=3)
        bx.annotate(f"{low:.2f} to {high:.2f} T", ((low+high)/2, level),
                    xytext=(0, 13), textcoords="offset points", ha="center", color=color, fontsize=10)
    bx.set(xlabel="Perpendicular field (T)", yticks=[0, 1], yticklabels=["Clean", "Softer patch"],
           ylim=(-.55, 1.7), xlim=(8.25, 9.4))
    bx.text(.5, .045, "● retained     ○ uniform after relaxation", ha="center", va="bottom",
            transform=bx.transAxes, fontsize=8.5, color=INK)
    bx.set_title("Charge: the loss bracket moves", loc="left", color=INK, fontweight="bold", fontsize=11)
    fig.suptitle("Pinning position and resisting collapse are different tests", x=.08, y=.97,
                 ha="left", color=INK, fontsize=16, fontweight="bold")
    fig.text(.08, .885, "Synthetic anisotropy control · periodic triangular lattice · zero temperature",
             fontsize=10, color=SLATE)
    fig.subplots_adjust(left=.085, right=.985, top=.76, bottom=.15, wspace=.35)
    fig.savefig(output, dpi=220, facecolor=fig.get_facecolor())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    plot(json.loads(args.data.read_text()), args.output)
