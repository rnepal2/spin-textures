"""Finite-temperature paired-seed controls, identical initial frame and noise clock."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import argparse, subprocess, tempfile, json
import numpy as np
from .field import read_state, OUT, MAT, MU
from scipy.stats import beta

def run(L,s,peak,width,gap,T,seed,dt=.002,horizon=18.,count=2,single=False,base=False):
    cadence=.1; step=lambda t:round(t/dt)
    with tempfile.TemporaryDirectory(prefix='two-pulse-') as tmp:
        a,b=Path(tmp)/'input.bin',Path(tmp)/'output.bin'
        s.astype('<f8').tofile(a)
        w=0 if base else step(width)
        g=step(width+gap)
        n=0 if (single or base) else w
        args=[OUT/'double_heun',L.nx,L.ny,1,4,T,dt,step(horizon),step(cadence),seed,count,MAT.exchange_mev,MAT.dmi_mev,MAT.anisotropy_mev,.1,a,b,'spins',w,peak,0,g,n]
        subprocess.run(list(map(str,args)),check=True)
        frames=np.fromfile(b,dtype='<f8').reshape(-1,L.ny,L.nx,3)
    t=np.arange(len(frames))*cadence
    q=np.array([L.charge(f) for f in frames])
    minz=frames[...,2].min(axis=(1,2))
    after=width+(0 if (single or base) else width+gap)+10.
    end_index=np.argmin(abs(t-after)); span=round(2/cadence)
    def classify(j):
        post=q[max(0,j-span):j+1]
        return 'lost' if np.all(abs(post)<.5) else 'retained' if np.all(abs(post+1)<.5) else 'unresolved'
    endpoint=classify(end_index); full=classify(len(t)-1)
    events=np.flatnonzero((q[1:]>-.5)&(q[:-1]<-.5))
    return dict(n=L.nx,peak_T=peak,width_ps=width,gap_ps=gap,T_K=T,seed=seed,dt_ps=dt,mode='baseline' if base else 'single' if single else 'double',observation_ps=float(t[end_index]),outcome=endpoint,equal_horizon_outcome=full,event_brackets_ps=[[float(t[k]),float(t[k+1])] for k in events],Q=q.tolist(),min_mz_final=float(minz[-1]),max_norm_error=float(np.max(abs(np.linalg.norm(frames,axis=-1)-1))))
