"""Visualize independent core-local position audit."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from research_palette import apply_mpl

def render(data,out,theme):
    colors=apply_mpl(theme)
    fig,ax=plt.subplots(1,3,figsize=(11,4.25),gridspec_kw={'width_ratios':[1,1,.85]})
    fig.subplots_adjust(left=.085,right=.963,bottom=.23,top=.69,wspace=.34)
    fig.text(.083,.947,'THERMAL TRANSPORT  /  POSITION ESTIMATOR AUDIT',fontsize=9.5,color=colors['muted'],weight='bold')
    fig.text(.083,.835,'Track the core, not just the surrounding spins',fontsize=20,weight='bold')
    labels=[('whole_box','Whole-box centroid',colors['collapse'],'--'),('negative_core','Negative-core centroid',colors['density_negative'],'-')]
    for j,(per,title) in enumerate([('36','A   Short wavelength'),('72','B   Long wavelength')]):
        b=ax[j]
        for code,lab,c,style in labels:
            arr=np.array(data['by_profile'][per][code]['estimates'])[:,1]
            b.plot(data['sampling_times_ps'],arr[:,0],style,lw=2,color=c,label=lab)
            b.fill_between(data['sampling_times_ps'],arr[:,1],arr[:,2],color=c,alpha=.12,lw=0)
        b.set(title=title,xlabel='Elapsed time (ps)')
        b.axhline(0,color=colors['axis'],ls=':',lw=1)
    ax[0].set_ylabel('Direction-odd Δy (nm)')
    ax[1].sharey(ax[0])
    bounds=np.concatenate([np.asarray(data['by_profile'][per][code]['estimates'])[:,1,1:]
                           for per in ('36','72') for code,*_ in labels])
    ax[0].set_ylim(min(0.,bounds.min())-.03,bounds.max()+.04)
    ax[1].tick_params(labelleft=False)
    ax[0].legend(loc='upper left',fontsize=8)
    for j,(code,lab,c,sty) in enumerate(labels):
        vals=np.array(data['profile_contrasts'][code]['per_seed_endpoint'])[:,1]
        offs=np.linspace(-.13,.13,len(vals))
        ax[2].scatter(vals,j+offs,s=24,color=c,alpha=.8)
        m,lo,hi=data['profile_contrasts'][code]['estimates'][-1][1]
        ax[2].errorbar(m,j,xerr=[[m-lo],[hi-m]],fmt='D',ms=5,color=c,capsize=4,lw=2)
    ax[2].axvline(0,color=colors['axis'],ls=':',lw=1)
    ax[2].set(title='C   Profile contrast at 40 ps',xlabel='Long − short Δy (nm)',yticks=[],ylim=(1.42,-.42))
    for b in ax:
        b.title.set_position((0.0,1.0));b.title.set_ha('left');b.title.set_fontweight('bold');b.title.set_fontsize(10)
        b.grid(alpha=.48)
        b.spines[['top','right']].set_visible(False)
    fig.text(.083,.093,'Five exact seed replays, 72² periodic lattice, 4 T bias, 25 K mean. Colors distinguish how the core position was measured.',fontsize=9,color=colors['muted'])
    fig.text(.083,.052,'Shading / error bars show pointwise 95% intervals across the matched seed blocks; diamonds are the five-seed mean.',fontsize=8.4,color=colors['muted'])
    for ex in ('.png','.svg'):
        fig.savefig(out.with_suffix(ex),dpi=220)
    plt.close(fig)

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('data_dir',type=Path);p=a.parse_args().data_dir
    d=json.loads((p/'local-audit-comparison.json').read_text())
    for theme in ('dark','light'):
        render(d,p/f'thermal-gradient-position-audit-{theme}',theme)
