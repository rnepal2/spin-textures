"""Draw the calculated sample map, not a filled phase-boundary reconstruction."""
from pathlib import Path
from collections import Counter
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MultipleLocator
HERE=Path(__file__).resolve().parent
D=json.loads((HERE/'summary.json').read_text())
families=['spiral','triangular','square','uniform','unresolved']
labels=['Spiral','Triangular','Square','Uniform','Unresolved']
markers=['^','o','s','D','x']
colors=[['#395C9A','#00726B','#B54033','#414654','#7E8994'],['#9DB6FF','#6DD3C0','#F08A84','#E2DADC','#87919D']]
for i,mode in enumerate(('light','dark')):
    bg,ink,grid=('#ffffff','#202530','#e5e7eb') if i==0 else ('#14191f','#e8e7e2','#303740')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.edgecolor':ink,'axes.labelcolor':ink,
                         'xtick.color':ink,'ytick.color':ink,'text.color':ink,'svg.fonttype':'none',
                         'pdf.fonttype':42,'axes.linewidth':.65, 'figure.dpi':135})
    fig,ax=plt.subplots(figsize=(183/25.4,118/25.4),facecolor=bg)
    ax.set_facecolor(bg)
    # Sufficient analytic uniform regions, not fitted boundaries.
    xx=np.linspace(-1.58,2.6,850)
    floor=np.where(xx>=2, -.075, np.maximum(2,2*xx+1))
    ax.fill_between(xx, floor, 4.55, where=(floor<=4.55),color=colors[i][3],alpha=.095,linewidth=0)
    ax.grid(axis='y',color=grid,lw=.6,zorder=0)
    for j,(family,label,m) in enumerate(zip(families,labels,markers)):
        p=[(s['a'],s['h']) for s in D['points'] if s['family']==family]
        if p: ax.scatter(*np.array(p).T,c=colors[i][j],s=10,marker=m,linewidths=.66 if m=='x' else 0,label=label,zorder=3)
    for k in D['brackets']:
        ax.vlines(k['a'], k['lo'], k['hi'],colors=ink,linewidth=1.3,zorder=2)
    ax.set_xlim(-1.58,2.6);ax.set_ylim(-.075,4.55)
    ax.set_xlabel('Anisotropy, $A_sJ/D^2$');ax.set_ylabel('Field, $HJ/D^2$')
    ax.xaxis.set_major_locator(MultipleLocator(.5));ax.yaxis.set_major_locator(MultipleLocator(1))
    for spine in ('right','top'):ax.spines[spine].set_visible(False)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.145),ncol=5,frameon=False,handletextpad=.3,columnspacing=.8,fontsize=8.5)
    fig.subplots_adjust(left=.105,right=.988,top=.977,bottom=.195)
    out=HERE/mode;out.mkdir(exist_ok=True)
    for f in ['svg','pdf','png']:fig.savefig(out/f'rashba-candidate-map.{f}',dpi=450,facecolor=bg)
    plt.close(fig)
