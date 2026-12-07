"""Render an article-ready chart from one or more thermal experiment manifests."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from research_palette import apply_mpl


def plot(inputs, output, theme="dark"):
    t = apply_mpl(theme)
    rows = [c for path in inputs for c in json.loads(path.read_text())["conditions"]]
    rows = [r for r in rows if r["dt_ps"] == .001]
    fields = sorted({x["field_T"] for x in rows})
    temperatures = sorted({x["temperature_K"] for x in rows})
    colors = [t["escape"], t["collapse"], t["accent"], t["muted"]]
    linestyles = ["-", "--", "-.", ":"]
    series = {K: (colors[i % len(colors)], linestyles[i % len(linestyles)])
              for i, K in enumerate(temperatures)}
    fig, axes = plt.subplots(1, len(fields), sharey=True, squeeze=False,
                             figsize=(11.5, 4.4), facecolor=t["bg"])
    fig.subplots_adjust(top=.76, bottom=.21, left=.09, right=.97, wspace=.15)
    fig.text(.09,.914,"How long does the winding hold?",fontsize=24,weight="bold")
    fig.text(.09,.841,"Seeded thermal quenches · periodic triangular layer · 1 fs timestep",
             fontsize=11,color=t["muted"])
    for index, (f, ax) in enumerate(zip(fields, axes[0])):
        ax.set_facecolor(t["panel"])
        ax.spines[["top","right"]].set_visible(False)
        ax.set(ylim=(-.045, 1.09))
        ax.set_title(f"{chr(97+index)}   {f:g} T", loc="left", fontsize=12, weight="bold")
        ax.grid(axis="y",color=t["grid"],lw=.8)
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
            color, ls = series[r["temperature_K"]]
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
    fig.text(.09,.065,"+ Censored at last ascertainable time · Endpoint bars: exact 95% intervals · The 8 T panel uses separate stress-test seeds",
             color=t["muted"],fontsize=9)
    fig.savefig(output, dpi=300, facecolor=t["bg"])
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("inputs",type=Path,nargs="+")
    parser.add_argument("--theme", choices=("dark", "light"), default="dark")
    a=parser.parse_args()
    plot(a.inputs,a.output,a.theme)
