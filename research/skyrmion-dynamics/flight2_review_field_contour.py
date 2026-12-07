"""Review version: interpolate only between densely sampled deterministic brackets."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from research_palette import apply_mpl


def plot(data, out, theme):
    c=apply_mpl(theme)
    retain,loss,uncertain=c["escape"],c["collapse"],c["muted"]
    labels={"retained":("Winding retained",retain,"o"),
            "lost":("Lost by return to 4 T",loss,"s"),
            "post":("Lost after return to 4 T",loss,"D"),
            "unresolved":("Unresolved",uncertain,"x")}
    def timing(row):
        if row["outcome"]!="lost" or not row["sampled_jump_brackets_ps"]:
            return row["outcome"]
        return "post" if row["sampled_jump_brackets_ps"][-1][0]>=row["pulse_window_ps"] else "lost"

    coarse=[r for r in data["runs"] if (r["size"],r["dt_ps"],r["recovery_ps"])==(48,.002,10.)
            and r["peak_T"] in data["coarse_fields_T"] and r["pulse_window_ps"] in data["coarse_widths_ps"]]
    keyed={(r["peak_T"],r["pulse_window_ps"]):r for r in data["runs"] if (r["size"],r["dt_ps"],r["recovery_ps"])==(48,.002,10.)}
    left_right_ticks=[.25,.5,1.,2.,4.,8.,16.]
    fig, axes=plt.subplots(1,2,figsize=(13.6,7.7))
    fig.subplots_adjust(left=.093,right=.956,bottom=.19,top=.735,wspace=.235)
    fig.text(.09,.955,"ZERO-TEMPERATURE  /  PERIODIC BULK",fontsize=10.5,color=c["accent"],weight="bold")
    fig.text(.09,.881,"When does a field pulse erase winding?",fontsize=29,weight="bold")
    fig.text(.09,.825,"Each pulse returns to 4 T. Interpolation is limited to densely sampled switching brackets.",fontsize=12,color=c["muted"])
    for ax in axes:
        ax.set_xscale("log",base=2)
        ax.set_xlim(.21,18.5)
        ax.set_xticks(left_right_ticks,[f"{i:g}" for i in left_right_ticks])
        ax.set_ylim(4.75,10.25)
        ax.set_yticks([5,6,7,8,9,10])
        ax.grid(alpha=.72,linewidth=.8)
        ax.set_axisbelow(True)
        ax.spines[["top","right"]].set_visible(False)
        ax.set_xlabel("Rectangular pulse length (ps)",labelpad=9)
        ax.axhspan(8.4375,8.46875,color=c["muted"],alpha=.34,zorder=1)
    axes[0].set_ylabel("Peak perpendicular field (T)",labelpad=10)
    axes[0].set_title("a   Sampled outcomes",loc="left",weight="bold",fontsize=15,pad=13)
    axes[1].set_title("b   Brackets and supported guide",loc="left",weight="bold",fontsize=15,pad=13)
    # Limit interpolation to the predeclared densely refined block. No line
    # connects the isolated points at 9, 9.5, 10 T or the 4 ps amplitude bracket.
    dense=sorted([q for q in data["observed_intervals"] if 6.50<=q["peak_T"]<=8.50],
                 key=lambda q:q["peak_T"])
    if len(dense)>1:
        y=np.array([q["peak_T"] for q in dense])
        x=np.array([q["widths_ps"] for q in dense])
        assert len(y)==16 and y[0]==6.5 and y[-1]==8.5
        assert np.max(np.diff(y))<=.25 and np.all(x[:,0]<x[:,1])
        assert all(q["outcomes"]==["retained","lost"] for q in dense)
        assert np.all(np.diff(x[:,0])<0) and np.all(np.diff(x[:,1])<0)
        assert np.max(np.diff(x,axis=1))<=.0400000001
        ys=np.linspace(y[0],y[-1],150)
        low=np.interp(ys,y,x[:,0]); high=np.interp(ys,y,x[:,1])
        axes[1].fill_betweenx(ys,low,high,color=c["accent"],alpha=.36,lw=0,zorder=2)
        axes[1].plot((low+high)/2,ys,color=c["accent"],lw=1.55,zorder=2)
        axes[1].annotate("Linear guide inside the dense block",
                         xy=(1.18,7.87),xytext=(2.35,7.61),color=c["accent"],fontsize=9,
                         arrowprops=dict(arrowstyle="-",lw=.8,color=c["accent"]))
    for state,(n,color,sym) in labels.items():
        got=[r for r in coarse if timing(r)==state]
        if got:
            axes[0].scatter([r["pulse_window_ps"] for r in got],[r["peak_T"] for r in got],s=25,marker=sym,facecolors="none" if state=="post" else color,edgecolors=color,zorder=3)
    for bracket in data["observed_intervals"]:
        b=bracket["peak_T"]
        lo,hi=bracket["widths_ps"]
        axes[1].plot([lo,hi],[b,b],color=c["ink"],linewidth=1.3,zorder=3)
        for w,tag in zip((lo,hi),bracket["outcomes"]):
            state=timing(keyed[(b,w)])
            _,col,sym=labels[state]
            axes[1].scatter(w,b,s=42 if tag=="retained" else 17,marker=sym,
                            facecolors="none" if state in ("retained","post") else col,
                            edgecolors=col,zorder=5 if tag=="retained" else 4,alpha=.99)
    axes[1].text(.27,8.56,"Quasistatic loss bracket",color=c["muted"],fontsize=9)
    matched=[b for b in data.get("amplitude_intervals",[]) if b["width_ps"]==4. and b["outcomes"]==["retained","lost"]]
    if len(matched)==1:
        lo,hi=matched[0]["peaks_T"]
        if hi-lo<.1:
            center=(lo+hi)/2
            axes[1].plot([4.,4.],[lo,hi],color=c["accent"],marker="_",markersize=5,linewidth=1,zorder=5)
            axes[1].annotate(f"At 4 ps: {lo:.3f}–{hi:.3f} T",xy=(4.,center),xytext=(3.15,5.55),
                             color=c["accent"],fontsize=9,arrowprops=dict(arrowstyle="-",lw=.8,color=c["accent"]))
    axes[1].set_ylabel("Peak perpendicular field (T)",labelpad=10)
    legend=[Line2D([0],[0],marker=m,linestyle="None",color=col,markerfacecolor="none" if tag=="post" else col,label=n,markersize=6)
            for tag,(n,col,m) in labels.items()
            if tag!="unresolved" or data["outcomes"].get("unresolved",0)]
    fig.legend(handles=legend,bbox_to_anchor=(.086,.13),loc="upper left",ncol=len(legend),handletextpad=.4,columnspacing=1.8)
    fig.text(.09,.065,f"48 × 48 lattice, 0 K, 2 fs steps, 10 ps recovery. Panel b shading connects tested brackets; it is not a confidence interval.",
             fontsize=9.4,color=c["muted"])
    fig.savefig(out,dpi=300)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path); p.add_argument("out",type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    a=p.parse_args()
    plot(json.loads(a.data.read_text()),a.out,a.theme)
