"""Presentation-quality dark or light panel for defect parameter sweep."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from research_palette import apply_mpl


def render(saddle_json, weak_json, existing_json, output, theme):
    c=apply_mpl(theme)
    d=json.loads(saddle_json.read_text())
    n48=sorted((r for r in d['cases'] if r['size']==48),key=lambda r:-r['amplitude_meV'])
    n64=sorted((r for r in d['cases'] if r['size']==64),key=lambda r:-r['amplitude_meV'])
    assert all(r['status']=='validated_centered_index_one' for r in n48+n64)
    x=np.array([abs(r['amplitude_meV']) for r in n48])
    y=np.array([r['barrier_meV'] for r in n48])
    y64=np.array([r['barrier_meV'] for r in n64])
    np.testing.assert_allclose(y,y64,atol=4e-5,rtol=0)
    old=json.loads(existing_json.read_text())
    weak=json.loads(weak_json.read_text())
    bracket={-r['delta_K_peak_meV']:r['field_continuation']['bracket_T']
             for r in old['cases']+weak['cases'] if r['field_continuation']['status']=='bracketed'}
    intervals=np.array([bracket[a] for a in x])
    fig,ax=plt.subplots(1,2,figsize=(12,5.65))
    fig.subplots_adjust(left=.090,right=.96,bottom=.225,top=.71,wspace=.34)
    fig.text(.09,.935,'CONFINEMENT & DEFECTS',fontsize=11,color=c['accent'],weight='bold')
    fig.text(.09,.846,'A softer patch raises the collapse barrier',fontsize=27,weight='bold')
    fig.text(.09,.779,'One Gaussian anisotropy patch  •  σ = 0.85 nm  •  periodic triangular film',
             fontsize=12,color=c['muted'])
    for a in ax:
        a.set_facecolor(c['panel'])
        a.grid(axis='y',alpha=.58,lw=.75)
        a.set_xticks(x, [f'{v:g}' for v in x])
        a.set_xlim(-.03,.415)
        a.set_xlabel('Reduction in peak easy-axis K (meV per site)')
        a.spines[['top','right']].set_visible(False)
        a.set_axisbelow(True)
    ax[0].set_title('a   Centered collapse at 4 T',loc='left',fontsize=13,weight='bold')
    ax[0].set_ylabel('Barrier above relaxed skyrmion (meV)')
    ax[0].plot(x,y,c=c['collapse'],marker='o',lw=2,ms=6)
    ax[0].plot(x,y64,c=c['accent'],marker='s',mfc='none',ls='none',ms=8,mew=1.35)
    for xx,yy in zip(x,y):
        ax[0].annotate(f'{yy:.2f}',(xx,yy),xytext=(0,10),textcoords='offset points',
                       ha='center',fontsize=9,color=c['ink'])
    ax[0].set_ylim(35,49.7)
    ax[0].legend(['48² lattice','64² lattice'],fontsize=9,loc='upper left')
    a=ax[1]
    a.set_title('b   Loss after quasistatic relaxation',loc='left',fontsize=13,weight='bold')
    a.set_ylabel(r'Perpendicular bias $B_z$ (T)')
    lo,hi=intervals.T
    a.vlines(x,lo,hi,colors=c['accent'],lw=4)
    a.plot(x,lo,ls='none',marker='o',ms=6,c=c['escape'],label=r'$Q=-1$ retained')
    a.plot(x,hi,ls='none',marker='x',ms=7,mew=1.3,c=c['collapse'],label=r'$Q=0$ after relaxation')
    a.legend(fontsize=9,loc='upper left')
    a.set_ylim(8.26,10.03)
    fig.text(.090,.085,'The collapse saddle and the field-loss bracket are distinct tests. Neither is a measured lifetime.',
             fontsize=10,color=c['muted'])
    fig.savefig(output,dpi=300)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('saddle_json',type=Path)
    p.add_argument('weak_json',type=Path)
    p.add_argument('existing_json',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--theme',choices=['dark','light'],default='dark')
    args=p.parse_args()
    render(**vars(args))
