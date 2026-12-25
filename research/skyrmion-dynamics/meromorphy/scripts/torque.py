"""Zero-temperature field-gap map and torque-duration map on periodic atomistic lattices."""
import argparse,json,os,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import numpy as np
from .field import read_state,run,library,LIB,OUT
from current_gate import Driver,load_kernel,audit,diag,unwrap
from src.atomistic import TriangularLattice


def torque_run(lib,L,s0,dl,duration,dt=.004,recovery=40,cad=.5,save=None):
    # Reference diagnostics expect a two-axis boundary tuple.
    L=TriangularLattice(L.nx,L.ny,(True,True))
    a=s0.copy(); bg=np.zeros_like(a);bg[...,2]=1
    driver=Driver(L,lib); bgd=Driver(TriangularLattice(3,3,True),lib)
    bgs=np.zeros((3,3,3));bgs[...,2]=1
    normerr=0.;rows=[];frames=[]
    pulse_steps=round(duration/dt);stop=pulse_steps+round(recovery/dt)
    grid=sorted(set(range(0,stop+1,round(cad/dt)))|{pulse_steps,stop})
    def sample(k):
        bg[:]=bgs[0,0]
        d=diag(L,a,bg)
        d['time_ps']=k*dt;d['torque_T']=dl if k<pulse_steps else 0
        rows.append(d)
        if save:frames.append(a.copy().astype(np.float32))
    sample(0)
    for old,k in zip(grid[:-1],grid[1:]):
        drive=dl if old<pulse_steps else 0
        normerr=max(normerr,driver.advance(a,drive,dt,k-old),bgd.advance(bgs,drive,dt,k-old))
        sample(k)
    unwrap(rows,L);f=rows[-1]
    if abs(f['Q'])<.00001 and f['max_spin_difference_from_background']<.05 and f['background_min_mz']>.9 and f['min_mz']>.9:
        label='lost'
    elif abs(f['Q']+1)<.00001 and f['i'] is not None:
        label='retained'
    else:label='unresolved'
    ev=[[r['time_ps'],s['time_ps'],r['Q'],s['Q']] for r,s in zip(rows,rows[1:]) if abs(r['Q']-s['Q'])>.5]
    assert normerr<.01 and np.isfinite(a).all()
    if save:np.savez_compressed(save,time_ps=np.array([r['time_ps'] for r in rows]),spins=np.array(frames),q=np.array([r['Q'] for r in rows]),bg_min_mz=np.array([r['background_min_mz'] for r in rows]))
    return dict(n=L.nx,torque_T=dl,duration_ps=duration,dt_ps=dt,recovery_ps=recovery,temperature_K=0,field_T=4,alpha=.1,outcome=label,normerr=normerr,events=ev,background_min_mz=min(r['background_min_mz'] for r in rows),max_q=float(max(r['Q'] for r in rows)),min_q=float(min(r['Q'] for r in rows)),final=f,rows=rows)
