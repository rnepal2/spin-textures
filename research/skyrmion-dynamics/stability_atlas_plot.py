"""Plot the measured cells without interpolating across untested conditions."""
from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from stability_atlas_pilot import classify

COLORS={"retained":"#6cd5bd","edge":"#e6ac67","interior":"#eb8194",
        "unresolved-loss":"#ac9bda","unresolved-late":"#8794a5"}
LABELS={"retained":"Q retained","edge":"Edge escape","interior":"Interior collapse",
        "unresolved-loss":"Loss, route unclear","unresolved-late":"State unclear"}


def plot(root,out):
    p=json.loads((root/"protocol.json").read_text())
    cases={}
    for f in root.glob("case-*.json"):
        d=json.loads(f.read_text()); y,periodic,b,w,t,seed,dt=d["case"]
        if (y,periodic,dt)==(48,False,.002):
            cases.setdefault((b,w,t),{})[seed]=dict(d,**classify(d["trace"]))
    for dark in (True,False):
        bg,fg,sub=("#15191f","#edf3fb","#b9c7d8") if dark else ("#fff","#1a2535","#46556a")
        blank="#252c35" if dark else "#eef0f3"
        fig=plt.figure(figsize=(11.8,5.9),facecolor=bg)
        g=fig.add_gridspec(1,3,left=.10,right=.96,bottom=.33,top=.74,wspace=.14)
        fig.text(.10,.92,"When does a skyrmion lose its winding?",fontsize=24,color=fg,weight="bold")
        finished=len([1 for d in cases.values() if d])
        fig.text(.10,.85,f"Joint field–torque pilot · {finished}/27 cells sampled · open strip, 48 × 48 spins",fontsize=13,color=sub)
        for col,t in enumerate(p["temperature_K"]):
            ax=fig.add_subplot(g[0,col]); ax.set_facecolor(bg)
            for sp in ax.spines.values(): sp.set_visible(False)
            ax.set_title(f"{t} K",color=fg,fontsize=16,weight="bold",pad=15)
            ax.set_xlim(-.5,2.5); ax.set_ylim(-.5,2.5)
            ax.set_xticks(range(3),[f"{w:g}" for w in p["torque_equivalent_T"]])
            ax.set_yticks(range(3),[f"{b:g}" for b in p["peak_B_T"]] if col==0 else [])
            ax.tick_params(length=0,color=sub,labelcolor=fg,pad=7,labelsize=13)
            if col==0: ax.set_ylabel("Peak magnetic field (T)",color=fg,fontsize=14,labelpad=11)
            for ix,w in enumerate(p["torque_equivalent_T"]):
                for iy,b in enumerate(p["peak_B_T"]):
                    d=cases.get((b,w,t),{})
                    counts=Counter(x["outcome"] for x in d.values())
                    x0=ix-.46
                    for name,k in sorted(counts.items(),key=lambda nk:list(COLORS).index(nk[0])):
                        dx=.92*k/len(d)
                        ax.add_patch(Rectangle((x0,iy-.44),dx,.88,facecolor=COLORS[name]))
                        x0+=dx
                    if not d:
                        ax.add_patch(Rectangle((x0,iy-.44),.92,.88,facecolor=blank))
                    ax.text(ix,iy,str(len(d)) if d else "·",color="#152128" if d else sub,
                            ha="center",va="center",weight="bold",fontsize=13)
        fig.text(.53,.246,"Damping-like torque (field-equivalent T, not current density)",color=fg,ha="center",fontsize=14)
        items=[Patch(color=COLORS[k],label=n) for k,n in LABELS.items()]
        items.append(Patch(color=blank,label="Not yet sampled"))
        legend=fig.legend(handles=items,ncol=3,loc="lower center",bbox_to_anchor=(.53,.107),
                          frameon=False,labelcolor=fg,fontsize=11)
        fig.text(.10,.052,"Cell color shares show outcomes; numbers show runs. 36 ps pulse + 80 ps recovery. Pilot, not thresholds.",color=sub,fontsize=10.3)
        stem=out.with_name(out.name+("-dark" if dark else "-light"))
        fig.savefig(stem.with_suffix(".png"),dpi=230,facecolor=bg)
        fig.savefig(stem.with_suffix(".svg"),facecolor=bg,metadata={"Date":None})
        plt.close(fig)
    return cases


if __name__=="__main__":
    a=ArgumentParser(); a.add_argument("results",type=Path); a.add_argument("output_stem",type=Path)
    p=a.parse_args(); plot(p.results,p.output_stem)
