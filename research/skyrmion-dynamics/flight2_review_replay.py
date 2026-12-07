"""Matched-clock comparison of measured interior collapse and edge escape."""
from argparse import ArgumentParser
import json
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import animation
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

from stability_atlas_pilot import classify


def render(source, output):
    paths=[source/f"case-48-0-{b}-{t}-0-0-0.002" for b,t in ((8,0),(4,1))]
    titles=("Interior collapse","Edge escape")
    conditions=("8 T field · torque off","4 T bias · 1 T-equivalent torque pulse")
    data=[]
    for f in paths:
        zs=np.load(str(f)+".npz")
        tra=json.loads(Path(str(f)+".json").read_text())["trace"]
        data.append((zs["spins"][...,2],zs["time_ps"],np.array([x[:4] for x in tra]),classify(tra)))
    assert [v[-1]["outcome"] for v in data]==["interior","edge"]
    np.testing.assert_array_equal(data[0][1],data[1][1])
    bg,fg,muted="#15191f","#edf3fb","#b9c7d8"
    spin=LinearSegmentedColormap.from_list("winding",["#f294a8","#8d4d69","#33384a","#245c70","#8fe4d1"])
    fig=plt.figure(figsize=(16,9),dpi=120,facecolor=bg)
    gs=fig.add_gridspec(2,2,left=.075,right=.925,top=.76,bottom=.19,
                        height_ratios=(3.25,1),hspace=.36,wspace=.19)
    fig.text(.075,.92,"Two ways a skyrmion can disappear",color=fg,fontsize=31,weight="bold")
    fig.text(.075,.865,"Reference atomistic model · 0 K · same 48 × 48 open strip and relaxed start",color=muted,fontsize=16)
    stamp=fig.text(.075,.067,"",color=fg,fontsize=20)
    fig.text(.925,.073,"Pink: magnetization down  ·  Teal: up",color=muted,ha="right",fontsize=14)
    j,i=np.indices((48,48))
    pos=((i+j/2).ravel(),(j*np.sqrt(3)/2).ravel())
    panels=[]
    for n,(v,t,trace,event) in enumerate(data):
        ax=fig.add_subplot(gs[0,n]);ax.set_facecolor(bg);ax.set_aspect('equal');ax.axis('off')
        ax.set_title(titles[n],color=fg,pad=18,fontsize=20,weight='bold')
        ax.text(.5,1.006,conditions[n],color=muted,ha='center',va='bottom',transform=ax.transAxes,fontsize=13)
        dots=ax.scatter(*pos,c=v[0].ravel(),s=13,cmap=spin,vmin=-1,vmax=1,linewidths=0)
        q=fig.add_subplot(gs[1,n]);q.set_facecolor(bg)
        q.spines[['top','right']].set_visible(False)
        for s in ('bottom','left'):q.spines[s].set_color('#516075')
        q.set(xlim=(0,88),ylim=(-1.16,.27),xticks=(0,18,36,54,72,88),yticks=(-1,0))
        q.tick_params(colors=muted,labelsize=11)
        q.axvspan(0,36,color='#394e5c',alpha=.45,lw=0)
        q.plot(trace[:,0],trace[:,1],color='#8fe4d1',lw=2)
        q.plot(trace[:,0],trace[:,2],color='#f4b777',lw=1.35,ls='--')
        now=q.axvline(0,color=fg,lw=1.35)
        val=q.text(.97,.84,'',transform=q.transAxes,ha='right',fontsize=13,color=fg)
        panels.append((dots,now,val,v,trace))
    panels[0][1].axes.text(.93,.24,'Q',ha='right',color='#8fe4d1',transform=panels[0][1].axes.transAxes,fontsize=13)
    panels[1][1].axes.text(.93,.24,'Q  /  outward charge',ha='right',color='#f4b777',transform=panels[1][1].axes.transAxes,fontsize=13)
    times=data[0][1]
    # Slow down the first few measured intervals; only display actual saved states.
    indices=[0]*13+[k for k in range(1,11) for _ in range(6)]+list(range(11,111))+[110]*12
    def update(k):
        t=times[k]; stamp.set_text(f'{t:5.1f} ps   |   '+('PULSE' if t<36 else 'RECOVERY'))
        for dots,now,val,v,trace in panels:
            dots.set_array(v[k].ravel());now.set_xdata((t,t))
            tr=trace[2*k]; val.set_text(f'Q = {tr[1]:+.2f}    ·    Φ = {tr[2]:+.2f}')
    ani=animation.FuncAnimation(fig,update,frames=indices,cache_frame_data=False)
    ani.save(output,writer=animation.FFMpegWriter(fps=24,codec='libx264',
        extra_args=['-threads','2','-crf','19','-pix_fmt','yuv420p','-movflags','+faststart']))
    plt.close(fig)

if __name__=='__main__':
    p=ArgumentParser();p.add_argument('source',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();render(a.source,a.output)
