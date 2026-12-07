"""Plot the measured thermal-gradient pilot without implying a device calibration."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from research_palette import apply_mpl


def render(source, output, theme):
    data=json.loads(source.read_text())
    style=apply_mpl(theme)
    rec=data['cohorts'][0]
    colors=[style['spin_up'],style['muted'],style['collapse']]
    markers=['s','D','o']
    labels=['Reversed gradient','Uniform bath','Forward gradient']
    fig,axes=plt.subplots(2,2,figsize=(11.2,8.2),gridspec_kw={'width_ratios':[1.,1.]})
    ax=axes.ravel()
    fig.subplots_adjust(left=.09,right=.956,bottom=.121,top=.81,wspace=.31,hspace=.47)
    fig.text(.087,.934,'Does a temperature gradient move a skyrmion?',
             fontsize=23,weight='bold')
    fig.text(.088,.877, f"{data['shape'][0]} × {data['shape'][1]} periodic film  ·  "
             f"{data['field_T']:g} T bias  ·  {data['initial_gradient_magnitude_K_per_nm']:.2f} K/nm locally  ·  "
             f"{data['bath_period_nm']:.2f} nm bath period",
             color=style['muted'],fontsize=11)
    y=np.linspace(-.5,.5,241)*data['bath_period_nm']
    for i,(a,color,label,mark) in enumerate(zip(data['bath_amplitudes_K'],colors,labels,markers)):
        temp=data['mean_T_K']+a*np.sin(2*np.pi*y/data['bath_period_nm'])
        ax[0].plot(y,temp,color=color,ls=['--',':','-'][i],lw=2,label=label)
        alltraces=[r['runs'][i]['trace'] for r in rec['triplets']]
        tracks=[r[-1][1:3] for r in alltraces if r[-1][1] is not None]
        observed = np.array([[r[2] if r[2] is not None else np.nan for r in tr] for tr in alltraces])
        times = np.arange(len(alltraces[0]))*data['cadence_ps']
        # Show the same first three seeds in each paired condition behind the sampled mean.
        for tr in observed[:3]:
            ax[1].step(times,tr,where='post',color=color,alpha=.20,lw=.85)
        ax[1].step(times,np.nanmean(observed,axis=0),where='post',
                   color=color,ls=['--',':','-'][i],lw=2.1)
        ax[1].scatter(times[::4],np.nanmean(observed,axis=0)[::4],color=color,marker=mark,s=16)

        pts=np.asarray([x for x in tracks if x is not None])
        if pts.size:
            ax[2].scatter(*pts.T,color=color,marker=mark,alpha=.48,s=25,lw=0)
        avg=rec['summary']['drift'].get(['minus','uniform','plus'][i])
        if avg:
            ax[2].scatter(*avg['mean_nm'],color=color,edgecolor=style['ink'],marker=mark,s=65,lw=.9,zorder=4)
    ax[0].axvline(0,color=style['axis'],lw=.7)
    ax[0].set(xlabel='Position relative to start (nm)',ylabel='Bath temperature (K)')
    ax[1].axhline(0,color=style['axis'],lw=.7)
    ax[1].set(xlabel='Simulated time (ps)',ylabel='Along-gradient coordinate, Δy (nm)')
    ax[2].axvline(0,color=style['axis'],lw=.7)
    ax[2].axhline(0,color=style['axis'],lw=.7)
    ax[2].set(xlabel='Across gradient, Δx (nm)',ylabel='Along gradient, Δy (nm)')
    ax[2].set_aspect('equal',adjustable='datalim')
    names=['Across, Δx','Along, Δy']
    ax[3].axhline(0,color=style['axis'],lw=.7)
    for i,dt in enumerate(data['cohorts']):
        contrast=dt['summary']['drift'].get('odd_gradient')
        if not contrast or not contrast['ci95_nm']:
            continue
        m=np.asarray(contrast['mean_nm']); bounds=np.asarray(contrast['ci95_nm'])
        offsets=np.arange(2)+(.11 if i else -.11)
        ax[3].errorbar(offsets,m,yerr=np.stack([m-bounds[:,0],bounds[:,1]-m]),
                       capsize=3,fmt=['o','s'][i],color=[style['accent'],style['escape']][i],
                       label=f"{dt['dt_ps']*1000:g} fs, n={contrast['n']}")
    ax[3].set(xticks=np.arange(2),xticklabels=names,ylabel='Gradient-odd displacement (nm)')
    ax[3].legend(loc='best',fontsize=8.5,frameon=False)
    for a,l,title in zip(ax,'abcd',['Matched bath profiles','Sampled motion','Endpoints and means','Paired response']):
        a.set_title(f'{l}  {title}',loc='left',weight='bold',fontsize=11)
        a.grid(axis='y',alpha=.65,lw=.6)
        a.spines[['top','right']].set_visible(False)
    fig.legend(*ax[0].get_legend_handles_labels(),loc='lower left',bbox_to_anchor=(.085,.025),
               ncol=3,fontsize=9,handlelength=2.3)
    fig.text(.952,.05,f"{data['duration_ps']:g} ps endpoints; whiskers = 95% pilot intervals",
             color=style['muted'],fontsize=8.5,ha='right')
    fig.savefig(output,dpi=230)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path); p.add_argument('output',type=Path)
    p.add_argument('--theme',choices=('dark','light'),default='dark')
    render(**vars(p.parse_args()))
