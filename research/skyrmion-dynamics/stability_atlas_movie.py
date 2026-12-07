"""Replay the same measured atlas cell at all three temperatures."""
from argparse import ArgumentParser
import json
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.animation as animation
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.pyplot as plt
import numpy as np

from stability_atlas_pilot import PULSE, TEMPS, classify


def render(root, out, peak, torque):
    bg, fg, subtle = "#15191f", "#edf3fb", "#b9c7d8"
    spin = LinearSegmentedColormap.from_list("spins", ["#ef859b","#663e58","#343647","#1e6576","#7ae4d3"])
    fig = plt.figure(figsize=(14.08,7.92), dpi=100, facecolor=bg)
    grid=fig.add_gridspec(2,3,left=.07,right=.95,top=.76,bottom=.19,height_ratios=(3.8,1.),hspace=.38,wspace=.17)
    fig.text(.07,.90,"One pulse, three temperatures",color=fg,size=29,weight="bold")
    fig.text(.07,.844,f"{peak:g} T perpendicular field · {torque:g} T-equivalent spin torque · open strip",color=subtle,size=15)
    banner=fig.text(.07,.068,"",color=fg,size=17)
    fig.text(.95,.075,"Spin color: down (pink) to up (teal)",ha="right",color=subtle,size=12)
    qrows=[]
    for t in TEMPS:
        f=root/f"case-48-0-{peak:g}-{torque:g}-{t}-{870111 if t else 0}-0.002.json"
        qrows.extend(r[1] for r in json.loads(f.read_text())["trace"])
    qmin,qmax=min(-1.25,min(qrows)-.2),max(.25,max(qrows)+.2)
    qticks=[i for i in range(int(np.ceil(qmin)),int(np.floor(qmax))+1) if i % 2 == 0 or i == -1]
    panels=[]; clock=None
    for col,t in enumerate(TEMPS):
        f=root/f"case-48-0-{peak:g}-{torque:g}-{t}-{870111 if t else 0}-0.002.json"
        z=np.load(f.with_suffix(".npz"))
        v=z["spins"][...,2]; ts=z["time_ps"]
        if clock is not None: np.testing.assert_array_equal(clock,ts)
        clock=ts
        trace=json.loads(f.read_text())["trace"]; row=np.asarray([r[:4] for r in trace])
        np.testing.assert_allclose(row[::2,0],ts)
        j,i=np.indices(v.shape[1:]); mask=(i+j//2>=10)&(i+j//2<62)
        pos=((i+j/2)[mask],(j*np.sqrt(3)/2)[mask])
        ax=fig.add_subplot(grid[0,col]); ax.set_facecolor(bg)
        ax.set_aspect("equal"); ax.axis("off")
        ax.set_title(f"{t} K",color=fg,pad=8,size=16,weight="bold")
        dots=ax.scatter(*pos,c=v[0][mask],s=11,vmin=-1,vmax=1,cmap=spin,linewidths=0)
        qax=fig.add_subplot(grid[1,col]); qax.set_facecolor(bg)
        for side in ("top","right"): qax.spines[side].set_visible(False)
        for side in ("bottom","left"): qax.spines[side].set_color("#536172")
        qax.axvspan(0,PULSE,color="#445d66",alpha=.35,lw=0); qax.plot(row[:,0],row[:,1],color="#8bdaca",lw=1.45)
        qax.set(xlim=(0,116),ylim=(qmin,qmax),xticks=[0,36,80,116],yticks=qticks)
        qax.tick_params(length=3,colors=subtle,labelsize=10)
        needle=qax.axvline(0,color=fg,lw=1.15)
        qval=qax.text(.98,.84,"",ha="right",transform=qax.transAxes,color=fg,size=13)
        panels.append((v,mask,dots,needle,qval,row[::2,1]))
        print(t,classify(trace),flush=True)
    def update(n):
        time=clock[n]
        banner.set_text(f"{time:5.1f} ps   |   {'PULSE ON' if time<PULSE else 'RECOVERY · 4 T bias, torque off'}")
        for v,mask,dots,needle,qval,q in panels:
            dots.set_array(v[n][mask]); needle.set_xdata([time,time]); qval.set_text(f"Q = {q[n]:+.2f}")
    movie=animation.FuncAnimation(fig,update,frames=len(clock),cache_frame_data=False)
    movie.save(out,writer=animation.FFMpegWriter(fps=20,codec="libx264",extra_args=["-crf","19","-pix_fmt","yuv420p","-movflags","+faststart"]))
    plt.close(fig)


if __name__=="__main__":
    a=ArgumentParser(); a.add_argument("results",type=Path); a.add_argument("output",type=Path)
    a.add_argument("--peak",type=float,default=4.); a.add_argument("--torque",type=float,default=1.)
    p=a.parse_args(); render(p.results,p.output,p.peak,p.torque)
