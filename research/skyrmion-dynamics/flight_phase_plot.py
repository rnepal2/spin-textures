"""Render a single-point equilibrium methods and reciprocal-structure figure."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from research_palette import apply_mpl


def main(data, out, theme):
    bundle = json.loads(data.read_text())
    c = apply_mpl(theme)
    ref = bundle["references"]["rectangular_square_0deg"]
    rows = [r for r in bundle["runs"] if r["kind"]=="SC" and r["repeats_x"]==1
            and r["model"]=="mixed_5_to_1" and r["a"]==.6 and r["h"]==1.3 and r["accepted"]]
    best = min([r["rows"][-1] for r in rows],key=lambda r:r["energy"])
    mp = lambda ps:[(p["k_lab"],p["power_rel"]) for p in ps]
    p1=[(p["physical_wave"],p["relative_power"]) for p in ref["strongest_mode_pairs"]]
    p2=mp(best["peaks"])
    fig, ax = plt.subplots(1,2,figsize=(9.1,4.4),gridspec_kw=dict(wspace=.38))
    fig.subplots_adjust(top=.76,bottom=.25,left=.105,right=.97)
    fig.text(.105,.955,"Square seeds shear into a three-wave lattice",size=17,weight="bold",color=c["ink"],va="top")
    fig.text(.105,.865,r"Mixed Rashba/Dresselhaus 5:1;  $A_sJ/D^2=0.6$,  $HJ/D^2=1.3$",size=9,color=c["muted"],va="top")
    for aa, title, d, col, el, extra in (
        (ax[0],"a  Rectangular cell",p1,c["accent"],ref["energy"],"Two leading wave pairs"),
        (ax[1],"b  Free cell from a square seed",p2,c["escape"],best["energy"],"Three leading wave pairs")
    ):
        aa.set_title(title,fontsize=11,loc="left",weight="bold",color=c["ink"],pad=10)
        aa.axhline(0,color=c["grid"],lw=.8)
        aa.axvline(0,color=c["grid"],lw=.8)
        for ii,(k,p) in enumerate(d[:3]):
            points=np.array([k,-np.array(k)])
            aa.scatter(points[:,0],points[:,1],s=48*p,marker=["o","s","D"][ii],
                       edgecolor=col,lw=1.3,facecolor=(col if p>.35 else "none"),zorder=3)
        aa.set(xlim=(-1,1),ylim=(-.87,.87),xlabel=r"$k_xJ/D$",
               ylabel=r"$k_yJ/D$",aspect="equal",xticks=[-.8,0,.8],yticks=[-.8,0,.8])
        aa.text(0.,-.24,fr"$fJ/D^2={el:.9f}$" + "  ·  "+extra,
                transform=aa.transAxes,va="top",fontsize=8.5,color=c["ink"])
    fig.text(.105,.033,"Markers show opposite reciprocal vectors; marker area scales with relative spectral power.",
             size=8,color=c["muted"])
    fig.savefig(out,dpi=300)
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    o=p.parse_args()
    main(o.data,o.out,o.theme)
