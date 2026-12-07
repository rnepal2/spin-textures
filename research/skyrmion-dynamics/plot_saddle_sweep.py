"""Render the sampled saddle curves and the local ordering reversal."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from research_palette import apply_mpl


def render(source, destination, theme='dark'):
    data = json.loads(source.read_text())
    rows = np.array(data["rows"])
    lo, hi = data["bracket_T"]
    t = apply_mpl(theme)
    paper, ink = t["bg"], t["ink"]
    orange, green = t["collapse"], t["escape"]
    fig = plt.figure(figsize=(11.8,6.1), facecolor=paper)
    panels=fig.add_gridspec(1,2,width_ratios=(1.65,1),left=.087,right=.95,
                            bottom=.16,top=.72,wspace=.32)
    axes=[fig.add_subplot(panels[0,i]) for i in range(2)]
    fig.text(.087,.922,"ONE SKYRMION · TWO WAYS TO UNWIND",fontsize=11,
             weight="bold",color=t["muted"])
    fig.text(.087,.837,"Turn up the field, change the cheaper route",fontsize=24,
             weight="bold",color=ink)
    fig.text(.087,.778,
             f"Same nearest-neighbor model and strip at every field · {data['nx']} × {data['ny']} sites",
             fontsize=11,color=ink)
    for ax in axes:
        ax.set_facecolor(t["panel"])
        ax.grid(axis="y",color=t["grid"],lw=.8)
        ax.axvspan(lo,hi,color=t["accent"], alpha=.18, zorder=1)
        for i, label, color, marker, ls in [(1, "Interior collapse", orange, "o", "-"),
                                            (2, "Edge escape", green, "s", "--")]:
            ax.plot(rows[:,0], rows[:,i], marker=marker, ls=ls, c=color, ms=4, lw=2, label=label)
        ax.spines[['top','right']].set_visible(False)
        ax.spines[['left','bottom']].set_color(t["axis"])
        ax.tick_params(length=0,pad=5,labelsize=10,colors=ink)
        ax.set_xlabel("Perpendicular field (T)",color=ink)
    axes[0].set_ylabel("Energy above the skyrmion (meV)",color=ink)
    axes[0].set_ylim(bottom=0)
    axes[0].legend(loc="upper right",frameon=False,fontsize=10)
    axes[1].set_xlim(lo-.073,hi+.088)
    shown=rows[(rows[:,0]>=lo-.08) & (rows[:,0]<=hi+.088),1:]
    axes[1].set_ylim(shown.min()-.20,shown.max()+.20)
    for ax, title in zip(axes, ("a   Field sweep", "b   Zoom near the reversal")):
        ax.set_title(title, loc="left", fontsize=12, weight="bold", color=ink)
    fig.text(.087,.045,"Dots are verified saddles; lines guide the eye. The shaded bracket is for energies, not thermal rates.",fontsize=10,color=t["muted"])
    fig.savefig(destination, dpi=300, facecolor=paper)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("destination",type=Path)
    p.add_argument('--theme', choices=('dark', 'light'), default='dark')
    render(**vars(p.parse_args()))
