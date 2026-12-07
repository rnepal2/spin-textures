"""Render observed field × temperature winding-loss maps in repository themes."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
import numpy as np

from flight2_heat_audit import audit
from research_palette import apply_mpl

def series(data):
    cells={(c['field_T'],c['temperature_K']):c for c in data['cohorts'] if c['role']=='primary'}
    xs,ys=map(np.unique,zip(*cells))
    need={(b,t) for t in ys for b in xs}
    if need!=set(cells):
        raise ValueError('only balanced, rectangular grids may be plotted')
    return xs,ys,cells

def edges(vals):
    return np.r_[vals[0]-(vals[1]-vals[0])/2, (vals[1:]+vals[:-1])/2,
                  vals[-1]+(vals[-1]-vals[-2])/2]

def counts(cells,xs,ys,window):
    return np.array([[sum(r['observed'] and r['time_ps']<=window+1e-9 for r in cells[b,t]['runs'])
                       for b in xs] for t in ys])

def axis(ax,xs,ys,c):
    ax.set(xticks=xs,yticks=ys,xticklabels=[f'{x:g}' for x in xs],yticklabels=[f'{y:g}†' if y==60 else f'{y:g}' for y in ys],
           xlabel='Fixed perpendicular field (T)')
    ax.tick_params(length=0,pad=5)
    ax.set_facecolor(c['panel'])
    ax.spines[:].set_visible(False)

def heat(ax,xs,ys,d,n,c,cmap,labels=True):
    mesh=ax.pcolormesh(edges(xs),edges(ys),d/n,cmap=cmap,vmin=0,vmax=1,
                      linewidth=.8,edgecolor=c['bg'],shading='flat')
    axis(ax,xs,ys,c)
    if labels:
        for j,y in enumerate(ys):
            for i,x in enumerate(xs):
                v=d[j,i]/n
                r,g,b,_=cmap(v)
                ink='#101620' if r*.213+g*.715+b*.072>.56 else '#FFFFFF'
                ax.text(x,y,f'{d[j,i]}',ha='center',va='center',color=ink,fontsize=10,weight='bold')
    return mesh

def supported_contour(ax,xs,ys,observed,sides,c):
    # A segment is displayed only inside a 2x2 cell with all corners assigned to
    # a side after familywise adjustment and unambiguous sign geometry.
    drawn=0
    for i in range(len(xs)-1):
        for j in range(len(ys)-1):
            corners=sides[j:j+2,i:i+2]
            if np.any(corners==0) or abs(corners.sum())==4:
                continue
            if corners[0,0]==corners[1,1] and corners[0,1]==corners[1,0]:
                continue
            ax.contour(xs[i:i+2],ys[j:j+2],observed[j:j+2,i:i+2],levels=[.5],
                       colors=[c['ink']],linewidths=2,linestyles='dashed')
            drawn+=1
    return drawn

def render(data,report,path,theme,timing=False):
    c=apply_mpl(theme)
    xs,ys,cells=series(data)
    n=data['primary_prefix']
    h=data['observe_onset_through_ps']
    if timing and h<18:
        raise ValueError('timing view is built for an 18 ps ascertainment window')
    cmap=LinearSegmentedColormap.from_list('observed',(c['panel'],c['spin_up'],c['collapse']))
    w,h_in=(12.,5.2) if timing else (12.,6.3)
    f,ax=plt.subplots(1,3 if timing else 2,figsize=(w,h_in),
                      width_ratios=[1]*3 if timing else [1.35,1])
    f.subplots_adjust(left=.085,right=.905,top=.72,bottom=(.22 if timing else .19),wspace=.23)
    f.text(.085,.928,'When do heat and field erase winding?' if not timing else 'More time at the same field and temperature',
           fontsize=22,weight='bold')
    f.text(.085,.86,
           f'Periodic atomistic film · {n} independent noise seeds per cell · no open edge',
           fontsize=11,color=c['muted'])
    if timing:
        for i,window in enumerate((6,12,18)):
            d=counts(cells,xs,ys,window)
            mesh=heat(ax[i],xs,ys,d,n,c,cmap)
            ax[i].set_title(f'{"abc"[i]}  Loss by {window} ps',loc='left',weight='bold',pad=9)
        line='Each time view reuses the same trajectories. An onset counts only if subsequently confirmed over 2 ps.'
    else:
        d=counts(cells,xs,ys,h)
        mesh=heat(ax[0],xs,ys,d,n,c,cmap)
        ax[0].set_title(f'a  Observed loss by {h:g} ps',loc='left',weight='bold',pad=9)
        family=report['simultaneous_50_percent_side']
        cs={'uncertain':0,'low':-1,'high':1}
        sides=np.array([[cs[family[f'{b:g} T / {t:g} K']['side']] for b in xs] for t in ys])
        for_contour=sides.copy()
        for_contour[ys==60,:]=0  # Hot FM controls produced persistent winding from a uniform start.
        drawn=supported_contour(ax[0],xs,ys,d/n,for_contour,c)
        ax[1].pcolormesh(edges(xs),edges(ys),sides,linewidth=.8,edgecolor=c['bg'],
                         cmap=ListedColormap([c['spin_up'],c['panel'],c['collapse']]),
                         vmin=-1.5,vmax=1.5)
        axis(ax[1],xs,ys,c)
        ax[1].set_title('b  Which cells resolve 50%?',loc='left',weight='bold',pad=9)
        for j,t in enumerate(ys):
            for i,b in enumerate(xs):
                side=sides[j,i]
                ax[1].text(b,t,'<' if side<0 else '>' if side else '·',ha='center',va='center',
                           color=('#101620' if theme=='dark' else '#FFFFFF') if side else c['muted'],
                           fontsize=13,weight='bold')
        line=('Dashed: interpolated 50% only in supported cells.' if drawn else
              'No continuous 50% contour is supported.')+' Right: simultaneous 95% limits; · is unresolved.'
    ax[0].set_ylabel('Bath temperature (K)')
    cbax=f.add_axes([.929,.30,.014,.29])
    bar=f.colorbar(mesh,cax=cbax,ticks=[0,.25,.5,.75,1.])
    bar.ax.set_yticklabels(['0%','25%','50%','75%','100%'])
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0,labelsize=9)
    f.text(.085,.093,'Numbers: runs with persistent net winding loss, not lifetimes.',fontsize=9,color=c['muted'])
    f.text(.085,.063,line,fontsize=9,color=c['muted'])
    f.text(.085,.033,'† At 60 K even uniform-start controls generated winding; this row does not identify the original texture.',fontsize=9,color=c['muted'])
    f.savefig(path,dpi=300)
    plt.close(f)
    return 0 if timing else drawn

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--theme',choices=('dark','light'),default='dark')
    p.add_argument('--timing',action='store_true')
    a=p.parse_args()
    data=json.loads(a.data.read_text())
    result=audit(data)
    print('Supported 50% contour cells:',render(data,result,a.output,a.theme,a.timing))
