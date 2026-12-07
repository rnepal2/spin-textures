"""A time-labeled replay of sampled centers; never interpolate spins or positions."""
import argparse
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from research_palette import apply_mpl


def render(source,out,theme,amp):
    raw=json.loads(source.read_text())
    group=next(x for x in raw["dose"][str(amp)]["cohorts"] if x["dt_ps"]==.002)
    paths=np.array([[r["trace"] for r in p["runs"]] for p in group["triplets"]],dtype=float)
    if not np.isfinite(paths).all():
        raise ValueError("Loss/absent center requires a distinct presentation; no missing positions are imputed.")
    t=np.arange(paths.shape[2])*raw["cadence_ps"]
    first=paths[0]; mean=np.mean(paths[:,:,:,1:],axis=0)
    c=apply_mpl(theme)
    fg, ax=plt.subplots(1,2,figsize=(12.8,7.2),dpi=150)
    fg.subplots_adjust(left=.083,right=.95,top=.707,bottom=.18,wspace=.25)
    fg.text(.082,.948,"SPIN TEXTURES   /   THERMAL GRADIENT",color=c["accent"],fontsize=11,weight="bold")
    fg.text(.082,.871,"Reverse the gradient, reverse the drift",fontsize=25,weight="bold")
    g=2*np.pi*amp/raw["period_nm"]
    fg.text(.082,.812,f"{raw['size']}² periodic lattice · 4 T bias · 25 K mean bath · "
                         f"±{g:.2f} K/nm at the starting center",fontsize=11,color=c["muted"])
    readout=fg.text(.082,.756,"",fontsize=16,color=c["ink"],weight="bold")
    fg.text(.082,.06,"Dots are recorded 1 ps samples. The three baths share noise within each seed; "
                        "the movie is not clock-speed playback.",fontsize=10,color=c["muted"])
    attrs=((c["spin_up"],"s","--","Hotter toward −y"),
           (c["muted"],"D",":","Uniform 25 K"),
           (c["collapse"],"o","-","Hotter toward +y"))
    lim=np.ceil(np.max(np.abs(first[:,:,1:]))*2)/2 + .15
    lim=max(1.5,lim)
    for a in ax:
        a.set_facecolor(c["panel"])
        a.grid(lw=.7,color=c["grid"])
        a.spines[["right","top"]].set_visible(False)
    ax[0].set(xlim=(-lim,lim),ylim=(-lim,lim),xlabel="Across gradient, Δx (nm)",ylabel="Along gradient, Δy (nm)")
    ax[0].set_aspect("equal",adjustable="box")
    ax[0].set_title(f"a   Example paths · seed {group['triplets'][0]['seed']}",loc="left",weight="bold",fontsize=11)
    margin=max(.15,.13*np.max(np.abs(mean[:,:,1])))
    ax[1].set(xlim=(0,t[-1]),ylim=(np.min(mean[:,:,1])-margin,np.max(mean[:,:,1])+margin),
              xlabel="Elapsed simulation time (ps)",ylabel="Mean Δy (nm)")
    ax[1].set_title(f"b   Mean along-gradient motion · {len(paths)} paired seeds",loc="left",weight="bold",fontsize=11)
    plt_lines=[]; marks=[]
    for col,m,style,label in attrs:
        plt_lines.append([a.plot([],[],style,color=col,lw=2,label=label)[0] for a in ax])
        marks.append([a.plot([],[],m,color=col,ms=6,markeredgecolor=c["panel"],markeredgewidth=1)[0] for a in ax])
    ax[1].legend(loc="upper left",fontsize=8.9)
    clock=ax[1].axvline(0,color=c["axis"],lw=.75,alpha=.75)
    r=subprocess.Popen(["ffmpeg","-hide_banner","-loglevel","error","-y","-f","rawvideo",
                        "-pixel_format","rgba","-video_size","1920x1080","-framerate","24",
                        "-i","-","-c:v","libx264","-threads","2","-crf","17","-pix_fmt","yuv420p",
                        "-movflags","+faststart",str(out)],stdin=subprocess.PIPE)
    for i,time in enumerate(t):
        for k in range(3):
            xx=first[k,:i+1,1]; yy=first[k,:i+1,2]
            yy_mean=mean[k,:i+1,1]
            for panel,x,y in ((0,xx,yy),(1,t[:i+1],yy_mean)):
                plt_lines[k][panel].set_data(x,y)
                marks[k][panel].set_data([x[-1]],[y[-1]])
        clock.set_xdata([time,time])
        qs=first[:,i,0]
        q="−1" if np.allclose(qs,-1,atol=1e-6) else ", ".join(f"{v:.2f}" for v in qs)
        readout.set_text(f"t = {time:04.1f} ps     ·     Q = {q} in all three example trajectories")
        fg.canvas.draw()
        frame=np.asarray(fg.canvas.buffer_rgba()).tobytes()
        for _ in range(5 + (24 if i==0 or i==len(t)-1 else 0)):
            r.stdin.write(frame)
    r.stdin.close()
    if r.wait():
        raise RuntimeError("ffmpeg encoding failed")
    plt.close(fg)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--theme",choices=("dark","light"),default="dark")
    p.add_argument("--amplitude",type=float,default=12.)
    a=p.parse_args(); render(a.raw,a.out,a.theme,a.amplitude)
