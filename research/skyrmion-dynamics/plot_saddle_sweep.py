"""Render the sampled saddle curves and the local ordering reversal."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def render(source, destination):
    data = json.loads(source.read_text())
    rows = np.array(data["rows"])
    lo, hi = data["bracket_T"]
    paper, ink = "#fbf8f0", "#122d36"
    orange, green = "#9e5124", "#16786c"
    fig = plt.figure(figsize=(11.8,6.1), facecolor=paper)
    panels=fig.add_gridspec(1,2,width_ratios=(1.65,1),left=.087,right=.95,
                            bottom=.16,top=.72,wspace=.32)
    axes=[fig.add_subplot(panels[0,i]) for i in range(2)]
    fig.text(.087,.922,"ONE SKYRMION · TWO WAYS TO UNWIND",fontsize=11,
             weight="bold",color="#4d6d72")
    fig.text(.087,.837,"Turn up the field, change the cheaper route",fontsize=24,
             weight="bold",color=ink)
    fig.text(.087,.778,
             f"Same nearest-neighbor model and strip at every field · {data['nx']} × {data['ny']} sites",
             fontsize=11,color=ink)
    for ax in axes:
        ax.set_facecolor(paper)
        ax.grid(axis="y",color="#d7e1db",lw=.8)
        ax.axvspan(lo,hi,color="#d9e5ef",zorder=0)
        for i,label,c in [(1,"Interior collapse",orange),(2,"Edge escape",green)]:
            ax.plot(rows[:,0],rows[:,i],"o-",c=c,ms=4,lw=2,label=label)
        ax.spines[['top','right']].set_visible(False)
        ax.spines[['left','bottom']].set_color("#9aaba7")
        ax.tick_params(length=0,pad=5,labelsize=10,colors=ink)
        ax.set_xlabel("Perpendicular field (T)",color=ink)
    axes[0].set_ylabel("Energy above the skyrmion (meV)",color=ink)
    axes[0].set_ylim(bottom=0)
    axes[0].legend(loc="upper right",frameon=False,fontsize=10)
    axes[1].set_xlim(lo-.073,hi+.088)
    shown=rows[(rows[:,0]>=lo-.08) & (rows[:,0]<=hi+.088),1:]
    axes[1].set_ylim(shown.min()-.20,shown.max()+.20)
    axes[1].set_title("Zoom near the reversal",loc="left",fontsize=12,weight="bold", color=ink)
    fig.text(.087,.045,"Dots are verified saddles; lines guide the eye. The shaded bracket is for energies, not thermal rates.",fontsize=10,color="#4d6d72")
    fig.savefig(destination,dpi=230,facecolor=paper)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("destination",type=Path)
    render(**vars(p.parse_args()))
