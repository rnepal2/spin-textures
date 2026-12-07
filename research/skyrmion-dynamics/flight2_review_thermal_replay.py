"""Render exactly two periodic trajectories from the audited field–temperature cohorts."""
from argparse import ArgumentParser
from pathlib import Path
import json
import tempfile

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from matplotlib.colors import LinearSegmentedColormap
from scipy.ndimage import map_coordinates

from current_gate import MAT
from thermal_gate import build, evolve, loss, relaxed
from src.atomistic import TriangularLattice

SELECTION=((10,8401000),(40,8404000))
N=48; FIELD=7.; END=20.; CAD=.4


def render(dataset, output):
    d=json.loads(dataset.read_text()); start,info=relaxed(N,FIELD)
    assert info["initial_sha256"]==d["initial_states"]["48:7"]["initial_sha256"]
    lattice=TriangularLattice(N,N,True)
    paths=[]
    with tempfile.TemporaryDirectory() as t:
        eng=Path(t)/'heun'; build(eng)
        for temp,seed in SELECTION:
            co=next(c for c in d['cohorts'] if c['role']=='primary' and c['size']==N
                    and c['field_T']==FIELD and c['temperature_K']==temp)
            row=next(r for r in co['runs'] if r['seed']==seed)
            spins=evolve(eng,start,field=FIELD,temperature=temp,dt=.002,horizon=END,cadence=CAD,
                         rng_seed=seed,noise_substeps=2,periodic=True)
            q=np.asarray([lattice.charge(s) for s in spins])
            assert np.flatnonzero(np.abs(q)<.5).tolist()==row["samples_below_half_charge"]
            assert abs(q[-1]-row['final_Q'])<1e-8
            assert loss(q,CAD)['observed']==row['observed']
            paths.append((temp,seed,spins,q,co['events'],co['n']))
    assert [r[3][-1].round() for r in paths]==[-1,0]
    bg,ink,sub,hi='#15191f','#edf3fb','#b9c7d8','#83e1cc'
    cmap=LinearSegmentedColormap.from_list('mz',['#ef9eb0','#705169','#252c41','#2a7380','#8ee5d3'])
    width,high=MAT.spacing_nm*N,MAT.spacing_nm*np.sqrt(3)*N/2
    yy,xx=np.meshgrid(np.linspace(0,high,330,endpoint=False),np.linspace(0,width,400,endpoint=False),indexing='ij')
    y=yy/(MAT.spacing_nm*np.sqrt(3)/2); x=xx/MAT.spacing_nm-y/2
    def image(s): return map_coordinates(s[:,:,2],(y,x),order=1,mode='grid-wrap')
    fig=plt.figure(figsize=(16,9),dpi=120,facecolor=bg)
    g=fig.add_gridspec(2,2,left=.09,right=.91,top=.76,bottom=.19,hspace=.35,wspace=.24,height_ratios=(3.7,1))
    fig.text(.09,.924,'Same field, different temperatures',size=30,weight='bold',color=ink)
    fig.text(.09,.867,'7 T static field · same relaxed start · periodic lattice with no escape edge',size=15,color=sub)
    stamp=fig.text(.09,.065,'',size=18,color=ink)
    fig.text(.91,.075,'One actual trajectory per temperature',size=13,ha='right',color=sub)
    time=np.arange(51)*CAD
    panel=[]
    for k,(temp,seed,spins,q,events,n) in enumerate(paths):
        a=fig.add_subplot(g[0,k]);a.axis('off')
        img=a.imshow(image(spins[0]),origin='lower',cmap=cmap,vmin=-1,vmax=1,extent=[0,width,0,high])
        a.set_title(f'{temp} K',color=ink,pad=15,fontsize=18,weight='bold')
        a.text(.5,1.012,f'{events}/{n} runs lost winding by 18 ps in this cohort',
               transform=a.transAxes,ha='center',color=sub,size=11.5)
        a=fig.add_subplot(g[1,k]);a.set_facecolor(bg)
        a.spines[['top','right']].set_visible(False)
        for s in ('bottom','left'):a.spines[s].set_color('#53687a')
        a.tick_params(colors=sub,labelsize=11)
        a.set(xlim=(0,20),ylim=(-1.15,.22),yticks=(-1,0),xticks=(0,5,10,15,20))
        a.axvspan(18,20,color='#394853',alpha=.5,lw=0)
        a.plot(time,q,color=hi,lw=2)
        now=a.axvline(0,color=ink,lw=1.4)
        value=a.text(.91,.84,'',ha='right',transform=a.transAxes,color=ink,size=14)
        panel.append((img,now,value,spins,q))
    writer=FFMpegWriter(fps=24,codec='libx264',extra_args=['-threads','2','-crf','19','-pix_fmt','yuv420p','-movflags','+faststart'])
    with writer.saving(fig,str(output),dpi=120):
        for k in [0]*8+[i for i in range(51) for _ in range(3)]+[50]*11:
            for img,now,value,spins,q in panel:
                img.set_data(image(spins[k]));now.set_xdata([time[k],time[k]])
                value.set_text(f'Q = {q[k]:+.0f}')
            stamp.set_text(f'{time[k]:04.1f} ps elapsed simulation time')
            writer.grab_frame()
    plt.close(fig)
    print([(t,seed,loss(q,CAD),int(np.rint(q[-1]))) for t,seed,_,q,*_ in paths])

if __name__=='__main__':
    a=ArgumentParser();a.add_argument('dataset',type=Path);a.add_argument('output',type=Path)
    p=a.parse_args();render(p.dataset,p.output)
