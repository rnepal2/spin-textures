"""Two rectangular field pulses in the validated spin-textures reference model."""
import sys, os, json, hashlib, argparse, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from flight_field_gate import initialize, library
from current_gate import Driver, audit
from src.atomistic import Material, TriangularLattice, MU_B_MEV_PER_T

OUT=Path(__file__).resolve().parents[1]/"build"
INITIAL=OUT.parent/"data/initial"
MAT=Material()
MU=MAT.moment_bohr*MU_B_MEV_PER_T
BIAS=4.
LIB=OUT/'field.so'

def read_state(n):
    p=INITIAL/f'initial-{n}.npy'
    if p.exists(): s=np.load(p); L=TriangularLattice(n,n,True)
    else: L,s=initialize(n)
    e,g=L.energy_gradient(s,MAT,BIAS)
    residual=float(np.max(np.linalg.norm(g-(g*s).sum(-1,keepdims=True)*s,axis=-1)))
    assert residual<2e-6 and abs(L.charge(s)+1)<1e-8,(n,residual)
    return L,s,dict(n=n,residual_meV=residual,Q=L.charge(s),sha256=hashlib.sha256(s.tobytes()).hexdigest())

def run(lib,L,s0,peak,width,delay,dt=.002,recovery=10.,cadence=.1,save=None,alpha=.1,single=False,peak2=None):
    if peak2 is None: peak2=peak
    if any(abs(round(t/dt)*dt-t)>1e-9 for t in (width,delay,recovery,cadence)):
        raise ValueError("Pulse, delay, recovery and cadence must align to timestep")
    step=lambda t: int(round(t/dt))
    w=step(width); gap=step(delay); end=2*w+gap if not single else w
    horizon=end+step(recovery); sample=step(cadence)
    edges=[0,w,end,horizon] if single else [0,w,w+gap,end,horizon]
    times=sorted(set(range(0,horizon+1,sample)) | set(edges))
    s=s0.copy(); D=Driver(L,lib,alpha=alpha)
    pars=D.parameters(0.)
    def field(k): return peak if k<w else peak2 if (not single and w+gap<=k<end) else BIAS
    def record(k,B):
        e=L.energy_gradient(s,MAT,B)[0].total_mev
        # area radius: negative-sz spin count; smooth magnetization deficit radius
        a=MAT.spacing_nm**2*np.sqrt(3)/2
        r=np.sqrt(a*np.count_nonzero(s[...,2]<0)/np.pi)
        rs=np.sqrt(a*np.sum(1-s[...,2])/(2*np.pi))
        return [k*dt,B,L.charge(s),r,rs,e,float(s[...,2].min()),float(s[...,2].sum())]
    rows=[record(0,field(0))]; frames=[s.astype(np.float32)] if save else None
    W=-MU*(field(0)-BIAS)*s[...,2].sum()
    maxerr=0.; drift=0.; prev=rows[0]
    for k0,k in zip(times[:-1],times[1:]):
        b=field(k0)
        maxerr=max(maxerr,lib.flight_field_integrate(*D.kernel_args,pars,s,dt,k-k0,b,b))
        before=record(k,b)
        drift=max(drift,before[5]-prev[5])
        if field(k)!=b:
            W-=MU*(field(k)-b)*before[-1]
            before[1]=field(k);before[5]=L.energy_gradient(s,MAT,field(k))[0].total_mev
        rows.append(before);prev=before
        if save: frames.append(s.astype(np.float32))
    arr=np.array(rows); q=arr[:,2]; final=arr[-1]
    outcome='retained' if abs(final[2]+1)<1e-6 else 'lost' if abs(final[2])<1e-6 and final[6]>.99 else 'unresolved'
    events=arr[np.flatnonzero(np.abs(np.diff(q))>.5),0].tolist()
    assert maxerr<1e-7 and drift<2e-5,(maxerr,drift)
    # For periodic geometry a finite Q jump must be through the discrete field.
    result=dict(n=L.nx,peak_T=peak,peak2_T=peak2,width_ps=width,gap_ps=delay,dt_ps=dt,temperature_K=0,alpha=alpha,
                recovery_ps=recovery,cadence_ps=cadence,single=single,outcome=outcome,event_left_ps=events,work_meV=float(W),
                net_energy_change_meV=float(final[5] - (rows[0][5]+MU*(peak-BIAS)*rows[0][-1])),
                norm_error=maxerr,energy_drift_meV=drift,rows=rows)
    if save: np.savez_compressed(save,rows=arr,spins=np.asarray(frames),peak=peak,width=width,gap=delay)
    return result
