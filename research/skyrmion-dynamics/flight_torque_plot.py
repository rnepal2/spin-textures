"""Present the torque controls in the shared dark/light research style."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from research_palette import apply_mpl


def draw(exp, baseline, out, theme):
    d=json.loads(exp.read_text())
    old=json.loads(baseline.read_text())
    c=apply_mpl(theme)
    orange,teal=c["collapse"],c["escape"]
    fig,axes=plt.subplots(2,2,figsize=(12.9,8.3),gridspec_kw=dict(height_ratios=[1.1,1]))
    fig.subplots_adjust(left=.083,right=.96,bottom=.12,top=.785,wspace=.34,hspace=.48)
    fig.text(.083,.944,"SPIN TEXTURES  /  DAMPING-LIKE TORQUE",fontsize=11,
             fontweight="bold",color=c["muted"])
    fig.text(.083,.872,"Small drive transports; a long strong pulse can erase",fontsize=23,fontweight="bold")
    fig.text(.083,.823,"48 × 48 unit spins · 4 T static bias · matched open and periodic runs",
             fontsize=11,color=c["muted"])
    a,b,e,f=axes.ravel()
    for panel,letter,title in zip((a,b,e,f), "abcd",
            ("Reverse the weak torque", "Change weak drive or duration",
             "Change the strong-pulse duration", "Account for the lost winding")):
        panel.set_facecolor(c["panel"])
        panel.set_title(f"{letter}   {title}",loc="left",fontweight="bold",pad=10)
        panel.grid(alpha=.65)
        panel.spines[["top","right"]].set_visible(False)
    def select(across,amp,pulse,dt=4,recovery=20):
        return next(x for x in d["runs"] if (x["across"],x["B_DL_T"],x["pulse_ps"],x["dt_fs"],x["recovery_ps"])==
                    (across,amp,pulse,dt,recovery))
    def lines(ax,row,cols,color,style,label=None):
        z=np.array([[np.nan if r[j] is None else r[j] for j in cols] for r in row["trace"]])
        ax.plot(z[:,0],z[:,1],ls=style,color=color,lw=2,label=label)
    for amp in (-.005,.005):
        for across,color,style,marker in (("periodic",orange,"-","o"),("open",teal,"--","s")):
            r=select(across,amp,160)
            lines(a,r,(2,3),color,style,across.capitalize() if amp>0 else None)
            p=r["pulse_end"]
            a.plot(p["dx_nm"],p["dy_nm"],marker=marker,ms=5,color=color)
    a.set(xlabel="Δx along strip (nm)",ylabel="Δy across strip (nm)",
          aspect="equal",xlim=(-.12,.12),ylim=(-.15,.15))
    a.annotate("+5 mT",xy=(.015,.113),xytext=(-.112,.114),fontsize=9)
    a.annotate("−5 mT",xy=(-.015,-.113),xytext=(.035,-.126),fontsize=9)
    a.legend(fontsize=8.6,loc="upper right",labelcolor=c["ink"])
    weak=[(.005,160),(.005,320),(.020,120)]
    positions=np.arange(3)
    for j,(across,color,face) in enumerate((("periodic",orange,orange),("open",teal,c["panel"]))):
        for i,(amp,t) in enumerate(weak):
            if across=="open" and t==320: continue
            dy = (next(q["pulse_end_dy_nm"] for q in old["low_torque_control"]["runs"]
                       if q["across"]==across) if amp==.020 else
                  select(across,amp,t)["pulse_end"]["dy_nm"])
            p=positions[i]+(-.10 if j==0 else .10)
            b.plot(p,dy,marker="o" if j==0 else "s",markersize=7,color=color,
                   markerfacecolor=face,label=across.capitalize() if i==0 else None)
            b.vlines(p,0,dy,color=color,linewidth=1,alpha=.7,
                     linestyles="solid" if j==0 else "dashed")
    b.set_xticks(positions,["5 mT\n160 ps","5 mT\n320 ps","20 mT\n120 ps"])
    b.set(ylabel="Across-strip displacement (nm)",ylim=(-.024,.45))
    b.legend(fontsize=9,loc="upper left")
    previous={r["across"]:r for r in old["runs"] if r["B_DL_T"]==1 and r["dt_fs"]==1}
    # For baseline trace: [time, Q, dx, dy, area, aspect, outward charge].
    for across,col in (("open",teal),("periodic",orange)):
        lines(e,previous[across],(0,1),col,"--" if across=="open" else "-",
              f"{across.capitalize()}, 60 ps")
    lines(e,select("open",1.,24,4,80),(0,1),c["muted"],":","Open, 24 ps")
    lines(e,select("open",1.,36,2,80),(0,1),c["accent"],"-.","Open, 36 ps")
    e.axvspan(36,48,color=c["accent"],alpha=.1)
    e.axvline(36,color=c["axis"],lw=.8,alpha=.7)
    e.annotate("36 ps drive off",xy=(36,-.68),xytext=(11,-.58),fontsize=8,
               arrowprops=dict(arrowstyle="-",color=c["axis"],lw=.8))
    e.set(xlabel="Elapsed simulation time (ps)",ylabel="Lattice charge Q",ylim=(-1.12,.1),xlim=(0,112))
    e.legend(fontsize=8.2,loc="upper left",ncols=2)
    base=np.array(previous["open"]["trace"],dtype=float)
    f.plot(base[:,0],base[:,1]-base[0,1],color=teal,lw=2,label="Q(t) − Q(0)")
    f.plot(base[:,0],-base[:,6],color=c["accent"],lw=1.8,ls="--",label="− outward charge flux")
    f.axvline(37.2,color=c["axis"],lw=.9,ls=":")
    f.set(xlabel="Elapsed simulation time (ps)",ylabel="Charge change / flux",ylim=(-.08,1.1),xlim=(0,80))
    f.legend(fontsize=8.6,loc="upper left")
    fig.text(.083,.043,"Drive labels are field-equivalent torque amplitudes, not applied fields or calibrated device currents.",fontsize=10,color=c["muted"])
    fig.savefig(out,dpi=300,facecolor=c["bg"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("baseline",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    a=p.parse_args()
    draw(a.data,a.baseline,a.output,a.theme)
