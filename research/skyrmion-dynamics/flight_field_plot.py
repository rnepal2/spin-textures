"""Present waveform trajectories and matched post-recovery outcomes."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from research_palette import apply_mpl


def figure(record, output, theme):
    c=apply_mpl(theme)
    fig, axes=plt.subplots(2,2,figsize=(12.7,7.7))
    fig.subplots_adjust(left=.095,right=.96,bottom=.16,top=.73,hspace=.52,wspace=.28)
    fig.text(.095,.937,"PERPENDICULAR MAGNETIC FIELD  •  ATOMISTIC SIMULATION",
             fontsize=10.5,weight="bold",color=c["muted"])
    fig.text(.095,.861,"Same peak field, different outcomes",
             fontsize=28,weight="bold",color=c["ink"])
    fig.text(.095,.803,"One relaxed skyrmion at 4 T • 48 × 48 periodic lattice • Zero temperature",
             fontsize=11.3,color=c["muted"])
    axb,axq,axr,axd=axes.ravel()
    for ax, label, title in zip(axes.ravel(),"abcd",
                              ["Field waveforms","Topological charge observations",
                               "Change the rise time","Change the pulse width"]):
        ax.set_title(f"{label}   {title}",loc="left",fontweight="bold",pad=9)
        ax.grid(axis="y",lw=.65,alpha=.6)
        ax.spines[["top","right"]].set_visible(False)
    for tr,color,name,style in [(record["examples"]["step"],c["collapse"],"Abrupt step","-"),
                                 (record["examples"]["ramp8"],c["escape"],"8 ps rise","--")]:
        t,B,q,*_=np.asarray(tr,dtype=float).T
        # Right-continuous switch at 16 ps; explicitly plot its jump.
        t_b=list(t); b_plot=list(B)
        k=t_b.index(16.)
        t_b.insert(k,16.); b_plot.insert(k,8.)
        axb.plot(t_b,b_plot,color=color,lw=2.0,ls=style,label=name)
        # Mark change intervals while retaining once-per-0.05-ps samples.
        for i in np.flatnonzero(np.abs(np.diff(q))>.5):
            axq.axvspan(t[i],t[i+1],color=color,alpha=.4)
        axq.step(t,q,where="post",color=color,lw=2.0,ls=style)
        marks=np.arange(0,len(t),max(1,len(t)//26))
        axq.scatter(t[marks],q[marks],s=9,color=color,marker="o" if style=="-" else "s",zorder=4)
    axb.set(ylim=(3.7,8.35),yticks=[4,6,8],ylabel="Field (T)",xlabel="Elapsed simulation time (ps)")
    axq.set(ylim=(-1.13,.13),yticks=[-1,0],ylabel="Lattice charge Q",xlabel="Elapsed simulation time (ps)")
    axb.legend(loc="lower center",fontsize=9.3,ncols=2,bbox_to_anchor=(.5,.04))
    for ax,data,key,label in [(axr,record["base_rises"],"ramp_ps","Rise time (ps), 16 ps pulse window"),
                              (axd,record["base_widths"],"pulse_window_ps","Abrupt 8 T pulse width (ps)")]:
        for outcome,col,marker in [("lost",c["collapse"],"x"),("retained",c["escape"],"o")]:
            subset=[r for r in data if r["outcome"]==outcome]
            ax.scatter([r[key] for r in subset],[1 if outcome=="lost" else 0]*len(subset),
                       c=col,marker=marker,s=58,lw=1.7,zorder=4)
        ax.set(yticks=[0,1],yticklabels=["Retained","Lost"],ylim=(-.30,1.28),xlabel=label)
        ax.set_ylabel("After recovery")
    faster_lost=max(x["ramp_ps"] for x in record["base_rises"] if x["outcome"]=="lost")
    slower_retained=min(x["ramp_ps"] for x in record["base_rises"] if x["outcome"]=="retained")
    short_retained=max(x["pulse_window_ps"] for x in record["base_widths"] if x["outcome"]=="retained")
    long_lost=min(x["pulse_window_ps"] for x in record["base_widths"] if x["outcome"]=="lost")
    axr.text(.52,.53,f"{faster_lost:g} ps loses Q\n{slower_retained:g} ps retains Q",
             transform=axr.transAxes,fontsize=10,color=c["ink"],va="center")
    axd.text(.52,.53,f"{short_retained:g} ps retains Q\n{long_lost:g} ps loses Q",
             transform=axd.transAxes,fontsize=10,color=c["ink"],va="center")
    fig.text(.095,.05,"Every protocol returns to 4 T for 10 ps. Path controls test this model, not a laboratory threshold.",
             fontsize=10,color=c["muted"])
    fig.savefig(output,dpi=300,facecolor=c["bg"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    a=p.parse_args(); figure(json.loads(a.data.read_text()),a.output,a.theme)
