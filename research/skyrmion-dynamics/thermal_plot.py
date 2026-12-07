"""Render an article-ready chart from one or more thermal experiment manifests."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot(inputs, output):
    rows = [c for path in inputs for c in json.loads(path.read_text())["conditions"]]
    rows = [r for r in rows if r["dt_ps"] == .001]
    fields = sorted({x["field_T"] for x in rows})
    palette = {20: "#197D7A", 40: "#B54D37"}
    plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": "#1A3041",
                         "axes.labelcolor": "#1A3041", "axes.edgecolor": "#B5C6C6",
                         "xtick.color": "#1A3041", "ytick.color": "#1A3041"})
    fig, axes = plt.subplots(1, len(fields), sharey=True, squeeze=False,
                             figsize=(11.5, 4.4), facecolor="#F8FBF8")
    fig.subplots_adjust(top=.76, bottom=.21, left=.09, right=.97, wspace=.15)
    fig.text(.09,.914,"How long does the winding hold?",fontsize=24,weight="bold")
    fig.text(.09,.841,"Seeded thermal quenches · periodic triangular layer · 1 fs timestep",
             fontsize=11,color="#476374")
    for f,ax in zip(fields,axes[0]):
        ax.set_facecolor("#F8FBF8")
        ax.spines[["top","right"]].set_visible(False)
        ax.set(title=f"{f:g} T", ylim=(-.045,1.09))
        ax.grid(axis="y",color="#D9E6E6",lw=.8)
        ax.tick_params(axis="both",length=0)
        ax.set_yticks([0,.25,.5,.75,1])
        curves=[r for r in rows if r["field_T"]==f]
        horizon = max(c["observation_window_ps"] for c in curves)
        ax.set(xlim=(0,horizon*1.03),xlabel="Time after heating (ps)")
        for r in curves:
            curve=r["survival"]
            xs=[0]+[v["time_ps"] for v in curve]
            ys=[1]+[v["survival"] for v in curve]
            h=r["observation_window_ps"]
            if xs[-1] < h:
                xs.append(h); ys.append(ys[-1])
            color=palette.get(r["temperature_K"],None)
            ls="-" if r["temperature_K"]==min(q["temperature_K"] for q in curves) else "--"
            n=len(r["trajectories"])
            d=sum(t["observed"] for t in r["trajectories"])
            ax.step(xs,ys,where="post",lw=2,ls=ls,color=color,
                    label=f"{r['temperature_K']:g} K · {d}/{n} losses")
            for s in curve:
                if s["censored"]:
                    ax.plot(s["time_ps"],s["survival"],"+" ,color=color,ms=7,mew=1.4)
            clo,chi = r["event_fraction_ci95"]
            ax.vlines(h,1-chi,1-clo,color=color,alpha=.4,lw=2)
        ax.legend(frameon=False,loc="lower left",fontsize=9)
    axes[0,0].set_ylabel("Fraction retaining net winding")
    fig.text(.09,.065,"+ Censored at last ascertainable time · Endpoint bars: exact 95% intervals · Not a material lifetime",
             color="#476374",fontsize=9)
    fig.savefig(output,dpi=220,facecolor=fig.get_facecolor())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("inputs",type=Path,nargs="+")
    a=parser.parse_args()
    plot(a.inputs,a.output)
