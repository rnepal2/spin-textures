"""Publication-style spatial audit of one escape, one collapse and an edge-rich case."""
from argparse import ArgumentParser
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from research_palette import apply_mpl


ESCAPE = "case-48-0-4-1-0-0-0.002-audit-1.json"
COLLAPSE = "case-48-0-8-0-40-870111-0.002-onset-audit-1.json"
SEEDED = "case-48-0-4-1-40-870111-0.002-audit-1.json"
NULL = "null-0-4-1-40-audit-1.json"


def data(base, name):
    return json.loads((base/name).read_text())["trace"]


def col(a,k): return np.array([s[k] for s in a])


def figure(base,out,theme):
    shade=apply_mpl(theme)
    fig, axs=plt.subplots(1,3,figsize=(15,5.5))
    fig.subplots_adjust(left=.08,right=.977,top=.70,bottom=.20,wspace=.32)
    fig.text(.08,.935,"SPIN TEXTURES   /   SPATIAL CHARGE DIAGNOSTICS",size=10,
             weight="bold",color=shade["accent"])
    fig.text(.08,.85,"Where the winding went",fontsize=28,weight="bold")
    fig.text(.08,.77,"48 × 48 open-strip replays  ·  36 ps drive  ·  model examples, not outcome rates",
             size=11,color=shade["muted"])
    ta,tb,tc,nc=[data(base,n) for n in (ESCAPE,COLLAPSE,SEEDED,NULL)]
    for i,(a,title) in enumerate(zip(axs,("Escape through an edge","Collapse in the interior","A noisy strip is not one core"))):
        a.set_facecolor(shade["panel"])
        a.set_title(f"{chr(97+i)}   {title}",fontsize=12,loc="left",weight="bold",pad=13)
        a.spines[["top","right"]].set_visible(False)
        a.grid(axis="y")
        a.set_xlabel("Simulated time (ps)")
        a.set_ylabel("Dimensionless charge")
        a.axhline(0,ls=":",lw=1,color=shade["muted"],alpha=.7)
    a,b,c=axs
    a.plot(col(ta,"t_ps"),col(ta,"Q"),color=shade["axis"],lw=2,label="Whole-strip Q")
    a.plot(col(ta,"t_ps"),col(ta,"flux"),color=shade["escape"],lw=2,label="Outward charge")
    a.axvline(36,ls=":",lw=1,color=shade["muted"],alpha=.7)
    a.set_xlim(0,116); a.set_ylim(-1.15,.45)
    a.text(.04,.92,"4 T · 1 T-eq. torque · 0 K",transform=a.transAxes,color=shade["muted"],fontsize=9)
    t=col(tb,"t_ps")
    b.plot(t,col(tb,"Q"),color=shade["axis"],lw=1.5,label="Whole-strip Q")
    b.plot(t,[r["Q_initial_disk"][1] for r in tb],color=shade["collapse"],lw=2,label="Q in 1.5 nm core disk")
    b.step(t,col(tb,"balance"),where="post",color=shade["escape"],lw=1.6,label="Charge-balance jump")
    tmark=next(r["t_ps"] for r in tb if any(e[2]>4 for e in r["events"]) and any(e[2]>4 for e in r["alt_events"]))
    b.axvspan(tmark-.2,tmark,color=shade["collapse"],alpha=.22)
    b.set_xlim(0,6); b.set_ylim(-1.25,1.9)
    b.text(.04,.92,"8 T · no torque · 40 K",transform=b.transAxes,color=shade["muted"],fontsize=9)
    for dat,x,lc,label,ls in ((tc,"Q",shade["axis"],"Q, with skyrmion","-"),(nc,"Q",shade["escape"],"Q, no seeded skyrmion","-")):
        c.plot(col(dat,"t_ps"),col(dat,x),color=lc,lw=1.25,alpha=.9,ls=ls,label=label)
    c.plot(col(tc,"t_ps"),[r["core"]["Q_local"][1] if r["core"] else np.nan for r in tc],
           color=shade["collapse"],lw=1.3,label="Q near largest down-spin patch")
    c.axvline(36,ls=":",lw=1,color=shade["muted"],alpha=.7)
    c.set_xlim(0,116); c.set_ylim(-3.6,.95)
    c.text(.04,.92,"4 T · 1 T-eq. torque · 40 K",transform=c.transAxes,color=shade["muted"],fontsize=9)
    a.legend(loc="center right",fontsize=8.5); b.legend(loc="upper right",bbox_to_anchor=(1,.87),fontsize=8.2)
    c.legend(loc="lower right",fontsize=8.1)
    fig.text(.08,.074,"The local disk excludes the noisy edges. A connected down-spin patch is a locator, not a topological invariant.",
             color=shade["muted"],fontsize=10)
    fig.savefig(out,dpi=300)


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--theme',choices=('light','dark'),default='dark')
    a=p.parse_args();figure(a.base,a.out,a.theme)
