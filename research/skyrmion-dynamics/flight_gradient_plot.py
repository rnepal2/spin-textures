"""Dark/light presentation plot from audited, paired endpoint summaries."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from research_palette import apply_mpl


def run(data,dest,theme):
    cs=json.loads(data.read_text())["cases"]
    primary=cs[0]
    c=apply_mpl(theme)
    fig,ax=plt.subplots(1,3,figsize=(13.8,5.7))
    fig.subplots_adjust(left=.075,right=.975,top=.70,bottom=.21,wspace=.36)
    fig.text(.075,.937,"SPIN TEXTURES   /   PAIRED THERMAL BATHS",size=10,
             weight="bold",color=c["accent"])
    fig.text(.075,.847,"Thermal bias moves the core toward the warm side",size=24,weight="bold")
    fig.text(.075,.776,
             f"4 T periodic monolayer  ·  25 K mean bath  ·  {primary['horizon_ps']:g} ps  ·  forward and reverse profiles share a noise seed",
             size=10.5,color=c["muted"])
    groups=(
        (primary,2.,'o',c["collapse"],f"{primary['size']}² · 2 fs"),
        (primary,1.,'D',c["accent"],f"{primary['size']}² · 1 fs subset"),
        *((s,2.,'s',c["escape"],f"{s['size']}² · 2 fs") for s in cs[1:]),
    )
    for axis in ax:
        axis.set_facecolor(c["panel"])
        axis.spines[["top","right"]].set_visible(False)
        axis.grid(axis="y",lw=.8)
        axis.tick_params(length=0,pad=5)
    for g,dt,mark,color,label in groups:
        xx,dy,dx,dye,dxe,nn=[],[],[],[],[],[]
        for d in g["dose"]:
            for a in d["cohorts"]:
                if abs(a["dt_ps"]*1000-dt)>1e-5:
                    continue
                s=a["summary"]["drift"]["odd_gradient"]
                vx,vy=s["mean_nm"]
                nn.append(s["n"])
                xe,ye=s["ci95_nm"]
                xx.append(d["initial_slope_K_per_nm"])
                dx.append(vx); dy.append(vy)
                dxe.append([vx-xe[0],xe[1]-vx]); dye.append([vy-ye[0],ye[1]-vy])
                if g is primary and dt==2. and a["mean_odd_xy"] is not None:
                    t=np.array(a["mean_odd_xy"])
                    color_time=[c["axis"],c["spin_up"],c["escape"],c["collapse"]][(len(xx)-1)%4]
                    ax[2].step(t[:,0],t[:,2],where="post",lw=1.7,c=color_time,
                               label=f"{xx[-1]:.2f} K/nm")
        if len(xx):
            label += f", n={min(nn)}" if min(nn)==max(nn) else f", n={min(nn)}–{max(nn)}"
            for axis,y,err in ((ax[0],dy,dye),(ax[1],dx,dxe)):
                # Slight display-only jitter separates different checks at the same slope.
                shift = 0 if g is primary and dt==2. else (-.14 if dt==1. else .14)
                axis.errorbar(np.array(xx)+shift,y,np.array(err).T,fmt=mark,ms=5,
                              color=color,capsize=3,lw=1.35,label=label)
    for i, (a, title) in enumerate(zip(ax,("Along gradient","Across gradient","Time traces"))):
        a.axhline(0,color=c["axis"],lw=.8)
        a.set_title(f"{'abc'[i]}   {title}",loc="left",fontsize=11,weight="bold",pad=11)
    ax[0].set_ylabel("Paired displacement Δy (nm)")
    ax[1].set_ylabel("Paired displacement Δx (nm)")
    ax[2].set_ylabel("Mean paired Δy (nm)")
    for a in ax[:2]:
        a.set_xlabel("Initial |∇T| (K/nm)")
        a.set_xticks([0,2,4,6,8])
    ax[2].set_xlabel("Elapsed simulation time (ps)")
    ax[2].set_xlim(0,primary["horizon_ps"])
    ax[0].legend(loc="upper left",fontsize=8.3)
    ax[2].legend(loc="upper left",fontsize=8.3)
    fig.text(.075,.075,"Paired estimate = (forward − reversed)/2. Whiskers: 95% intervals over seed pairs. "
             "Checks slightly offset on the x-axis. No calibrated heat flux.",size=9.5,color=c["muted"])
    fig.savefig(dest,dpi=300)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    x=p.parse_args(); run(x.data,x.out,x.theme)
