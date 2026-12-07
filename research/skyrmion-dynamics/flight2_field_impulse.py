"""Compare simulated spin outcomes at an equal rectangular field × time area."""
import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from research_palette import apply_mpl
from src.atomistic import MU_B_MEV_PER_T


def plot(files,out,theme):
    c=apply_mpl(theme)
    outcomes=[]
    for p in files:
        with np.load(p) as record:
            r=record["rows"]
            b,w=float(record["peak"]),float(record["width"])
            m=record["s"][np.flatnonzero(r[:,0]==w)[0],...,2].astype(np.float64).sum()
            m0=record["s"][0,...,2].astype(np.float64).sum()
        work=3*MU_B_MEV_PER_T*(b-4)*(m-m0)
        outcomes.append((b,w,r,work))
    areas=[(b-4)*w for b,w,_,_ in outcomes]
    np.testing.assert_allclose(areas,areas[0],atol=1e-10)
    fig,axs=plt.subplots(2,len(outcomes),figsize=(13,6.6),sharex=True,sharey="row",gridspec_kw=dict(height_ratios=(1,.64)))
    fig.subplots_adjust(left=.085,right=.967,top=.732,bottom=.18,wspace=.23,hspace=.29)
    fig.text(.084,.956,"PERIODIC BULK  /  MATCHED FIELD × TIME",color=c["accent"],size=10.5,weight="bold")
    fig.text(.084,.876,"Equal pulse area, different outcomes",size=27,weight="bold")
    fig.text(.084,.818,f"Every pulse adds {areas[0]:g} T·ps above the same 4 T baseline. The spin texture still distinguishes pulse shape.",
             size=11.5,color=c["muted"])
    diagnostics=[]
    for j,(b,w,r,work) in enumerate(outcomes):
        a,q=axs[:,j]
        state="Retained" if r[-1,2]<-.5 else "Lost"
        color=c["escape"] if state=="Retained" else c["collapse"]
        a.set_title(f"{b:g} T × {w:g} ps",weight="bold",fontsize=15,loc="left",pad=12)
        a.fill_between([0,w],[b,b],4,color=c["accent"],alpha=.20)
        a.plot([0,w,w,3.6],[b,b,4,4],color=c["accent"],linewidth=2)
        a.text(.97,.78,f"Net field work: {work:.1f} meV",transform=a.transAxes,ha="right",fontsize=8.8,color=c["muted"])
        print(f"{b:g} T × {w:g} ps: {state}, net field work {work:.4f} meV")
        a.set_ylim(3.75,10.7)
        a.set_yticks((4,7,10))
        q.step(r[:,0],r[:,2],where="post",color=color,linewidth=1.8)
        jumps=np.flatnonzero(np.abs(np.diff(r[:,2]))>.5)
        diagnostics.append(dict(peak_T=b,width_ps=w,net_field_work_meV=work,outcome=state.lower(),
                                jump_brackets_ps=[[r[i,0],r[i+1,0]] for i in jumps]))
        for i in jumps:
            q.axvspan(r[i,0],r[i+1,0],color=color,alpha=.35)
            q.text(r[i+1,0]+.06,-.47,f"{r[i,0]:g}–{r[i+1,0]:g} ps",fontsize=8,color=color)
        q.text(.95,.1 if state=="Lost" else .77,state,transform=q.transAxes,ha="right",weight="bold",color=color,fontsize=10.5)
        q.set_yticks((-1,0))
        q.set_ylim(-1.27,.275)
        q.set_xlim(0,3.6)
        q.set_xticks([0,1,2,3])
        q.set_xlabel("Elapsed simulation time (ps)")
        for ax in [a,q]:
            ax.grid(alpha=.72,linewidth=.75)
            ax.set_axisbelow(True)
            ax.spines[["top","right"]].set_visible(False)
            ax.axvline(w,ls="--",color=c["muted"],alpha=.6,lw=.8,zorder=0)
    axs[0,0].set_ylabel("Field (T)")
    axs[1,0].set_ylabel("Lattice charge, Q")
    fig.text(.084,.067,"Equal field-time area is not equal energy deposited. Charge traces use saved model states; shaded event brackets delimit captured frames.",fontsize=9.3,color=c["muted"])
    fig.savefig(out,dpi=300)
    plt.close(fig)
    return dict(initial_bias_T=4.,matched_excess_area_T_ps=areas[0],cases=diagnostics)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("files",nargs=3,type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    p.add_argument("--diagnostics",type=Path)
    a=p.parse_args()
    report=plot(a.files,a.out,a.theme)
    if a.diagnostics:
        a.diagnostics.write_text(json.dumps(report,indent=2)+"\n")
