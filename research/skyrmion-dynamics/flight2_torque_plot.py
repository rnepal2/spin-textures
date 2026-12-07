"""Evidence-first four-panel figure for the signed torque transport sweep."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from research_palette import apply_mpl


def draw(d,out,theme):
    c=apply_mpl(theme)
    fig, axs=plt.subplots(2,2,figsize=(13.8,9.2))
    fig.subplots_adjust(left=.083,right=.962,bottom=.12,top=.785,wspace=.28,hspace=.54)
    fig.text(.083,.944,'SPIN TEXTURES  /  DAMPING-LIKE TORQUE',fontsize=11,
             fontweight='bold',color=c['muted'])
    fig.text(.083,.875,'Spin torque drives motion; an open edge changes the outcome',
             fontsize=21,fontweight='bold')
    fig.text(.083,.832,'Atomistic Pd/Fe/Ir(111) reference · fixed 4 T bias · zero temperature',
             fontsize=11,color=c['muted'])
    geom=[('periodic',48,c['collapse'],'o','Periodic'),('open',48,c['escape'],'s','Open, 48 rows'),
          ('open',64,c['accent'],'D','Open, 64 rows')]
    look={(r['across'],r['ny'],r['B_DL_T'],r['pulse_ps'],r['dt_ps']):r for r in d['cases']}
    for ax,letter,title in zip(axs.ravel(),'abcd',
         ['Early speed rises with drive','Open edges alter trajectory angle','Reversing the torque reverses the track',
          'Winding follows two different fates']):
        ax.set_facecolor(c['panel'])
        ax.set_title(f'{letter}   {title}',loc='left',fontweight='bold',pad=10)
        ax.grid(alpha=.7)
        ax.spines[['top','right']].set_visible(False)
    a,b,t,q=axs.ravel()
    for g,w,col,marker,label in geom:
        for sign in (1,-1):
            cases=sorted([r for r in d['cases'] if r['across']==g and r['ny']==w and r['pulse_ps']==80
                          and r['dt_ps']==.004 and sign*r['B_DL_T']>0 and r['fit_6_18ps']],
                         key=lambda r:abs(r['B_DL_T']))
            if not cases: continue
            s=[1000*abs(r['B_DL_T']) for r in cases]
            fit=[r['fit_6_18ps'] for r in cases]
            kw=dict(color=col,marker=marker,markersize=5.5,linewidth=1.3,
                    linestyle='-' if sign>0 else ':',mfc=col if sign>0 else c['panel'])
            a.plot(s,[r['speed_m_s'] for r in fit],label=label if sign>0 else None,**kw)
            late=[(x,r['fit_20_60ps']['angle_deg']) for x,r in zip(s,cases) if r['fit_20_60ps']]
            if late:
                b.plot([x for x,_ in late],[(v-(180 if sign<0 else 0)+180)%360-180
                                          for _,v in late],**kw)
    for ax in (a,b):
        ax.set(xscale='log',xlabel='Torque magnitude |B$_{DL}$| (mT)')
    a.set(yscale='log',ylabel='Early centroid speed (m/s)')
    b.set(ylabel='Later velocity angle (°)')
    a.legend(loc='upper left',fontsize=9)
    a.text(.965,.07,'+ solid · − dotted',transform=a.transAxes,ha='right',fontsize=8.5,color=c['muted'])
    b.text(.03,.06,'− drive rotated by 180° to compare directions',transform=b.transAxes,
           fontsize=8.5,color=c['muted'])
    for g,w,col,marker,label in geom:
        for sign in (1,-1):
            r=look.get((g,w,sign*.2,80,.004))
            if not r: continue
            xy=np.array([[z[2],z[3]] for z in r['trace'] if z[0]<=80
                         and z[2] is not None and abs(z[1]+1.)<.05])
            if len(xy)==0: continue
            t.plot(*xy.T,color=col,lw=1.8,ls='-' if sign>0 else ':',label=label if sign>0 else None)
            t.plot(*xy[-1],color=col,marker=marker,ms=5,mfc=col if sign>0 else c['panel'])
    t.axhline(0,color=c['axis'],linewidth=.8)
    t.axvline(0,color=c['axis'],linewidth=.8)
    t.set(xlabel='Δx along strip (nm)',ylabel='Δy across strip (nm)')
    t.set_aspect('equal',adjustable='datalim')
    t.legend(loc='upper left',fontsize=8.5)
    t.text(.985,.065,'±200 mT',transform=t.transAxes,ha='right',color=c['muted'],fontsize=9)
    for g,w,col,marker,label in geom:
        r=look.get((g,w,1.,80,.004))
        if not r: continue
        tr=np.array([[z[0],z[1]] for z in r['trace']])
        q.plot(*tr.T,color=col,ls='-' if w==48 else '--',label=label,lw=2)
    q.axvspan(80,104,color=c['axis'],alpha=.13)
    q.text(92,.09,'off',ha='center',fontsize=9,color=c['muted'])
    q.set(xlabel='Elapsed simulation time (ps)',ylabel='Lattice charge Q',xlim=(0,104),ylim=(-1.12,.2))
    q.legend(loc='upper left',fontsize=8.5)
    fig.text(.083,.047,'Fits: speed 6–18 ps, angle 20–60 ps only while winding and a trackable core remain. Panel d: +1 T field-equivalent.',
             color=c['muted'],fontsize=9)
    fig.savefig(out,dpi=300,facecolor=c['bg'])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--theme',choices=['light','dark'],default='dark')
    a=p.parse_args()
    draw(json.loads(a.data.read_text()),a.out,a.theme)
