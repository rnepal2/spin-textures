"""Theme-matched survival and sensitivity figure for the expanded thermal runs."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from research_palette import apply_mpl


def select(data, size, field, temp, dt):
    return next(r for r in data["cohorts"] if (r["size"],r["field_T"],r["temperature_K"],r["dt_ps"])==(size,field,temp,dt))


def figure(data, target, theme):
    c=apply_mpl(theme)
    duration=data["observe_onset_through_ps"]
    f, axes=plt.subplots(1,3,figsize=(12.4,5),gridspec_kw={"width_ratios":[1,1,1.16]})
    f.subplots_adjust(left=.085,right=.98,top=.71,bottom=.23,wspace=.32)
    f.text(.085,.933,"Does heat erase the winding?",weight="bold",fontsize=24)
    f.text(.085,.855,"Uniform-temperature quenches in a periodic atomistic film",color=c["muted"],fontsize=13)
    f.text(.085,.794,f"{select(data,48,4,20,.002)['n']} fresh seeds per main condition  •  20 ps simulated  •  Confirmable onset through 18 ps",color=c["muted"],fontsize=10)
    values={20:(c["escape"],"-","o"),40:(c["collapse"],"--","s")}
    for i,field in enumerate((4,7)):
        ax=axes[i]
        ax.set_title(f"{'ab'[i]}   {field} T",loc="left",weight="bold",fontsize=13)
        for temp,(color,style,mark) in values.items():
            r=select(data,48,field,temp,.002)
            event=[s for s in r["survival"] if s["events"]]
            xs=[0]+[p["time_ps"] for p in event]+[duration]
            ys=[1]+[p["survival"] for p in event]+[1-r["events"]/r["n"]]
            ax.step(xs,ys,where="post",color=color,ls=style,lw=2.6 if temp==20 else 1.7,
                    label=f"{temp} K · {r['events']}/{r['n']} lost")
            ax.scatter([duration],[ys[-1]],marker=mark,color=color,s=33,zorder=5)
        ax.set(xlim=(-.15,duration+.55),ylim=(-.055,1.10),xticks=[0,6,12,18],
               yticks=[0,.25,.5,.75,1.],xlabel="Time since heating (ps)")
        if i==0:
            ax.set_ylabel("Fraction retaining winding")
        ax.legend(loc="lower left" if i==0 else "upper right",fontsize=9,frameon=False)
    ax=axes[2]
    ax.set_title("c   7 T · endpoint checks",loc="left",weight="bold",fontsize=13)
    settings=[(48,.002,"48² · 2 fs"),(48,.001,"48² · 1 fs"),(64,.002,"64² · 2 fs")]
    for i,(n,dt,label) in enumerate(settings):
        for temp,(color,_,mark) in values.items():
            r=select(data,n,7,temp,dt)
            p=r["events"]/r["n"]
            lo,hi=r["event_fraction_ci95"]
            x=i+(-.11 if temp==20 else .11)
            ax.errorbar(x,p,yerr=[[p-lo],[hi-p]],fmt=mark,color=color,capsize=3,lw=1.6,ms=6)
    ax.set(xlim=(-.4,2.4),ylim=(-.055,1.10),yticks=[0,.25,.5,.75,1.],
           ylabel="Loss by 18 ps",xticks=range(len(settings)),xticklabels=[s[2] for s in settings])
    for ax in axes:
        ax.set_facecolor(c["panel"])
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",lw=.7)
        ax.set_axisbelow(True)
        ax.tick_params(length=0)
    f.text(.085,.115,"Endpoint bars: exact 95% binomial intervals. 1 fs reuses eight Brownian seeds; 64² is a separate eight-seed size check.",
           color=c["muted"],fontsize=9)
    f.text(.085,.067,"Loss requires |Q| < 0.5 at all sampled times spanning 2 ps. The endpoints are finite-window fractions, not lifetimes.",
           color=c["muted"],fontsize=9)
    f.savefig(target,dpi=300)
    plt.close(f)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    a=p.parse_args()
    figure(json.loads(a.dataset.read_text()),a.output,a.theme)
