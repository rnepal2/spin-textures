"""Matched drift pilot for locally thermostatted triangular monolayers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import os
import subprocess
import tempfile

import numpy as np
from scipy.stats import t

from thermal_gate import MAT, REVISION, relaxed, loss, endpoint_interval
from src.atomistic import TriangularLattice

HERE = Path(__file__).resolve().parent


def build(dest):
    source = HERE / 'gradient_heun.cpp'
    command = [os.environ.get('CXX','c++'), '-O3','-std=c++17','-Wall','-Wextra','-Werror',
               str(source), '-o',str(dest)]
    subprocess.run(command, check=True)
    return dict(sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                compiler=subprocess.check_output([command[0],'--version'],text=True).splitlines()[0])


def center(a):
    """Fractional primitive coordinates using the squared down-spin deficit."""
    ny,nx = a.shape[:2]
    w = np.maximum(1-a[...,2],0)**2
    axes = [w.sum(axis=0),w.sum(axis=1)]
    return [float(np.angle(np.sum(np.exp(2j*np.pi*np.arange(len(m))/len(m))*m))*len(m)/(2*np.pi)
                  % len(m)) for m in axes]


def profile(n, j0, temperature, amplitude):
    row = temperature + amplitude*np.sin(2*np.pi*(np.arange(n)-j0)/n)
    return np.broadcast_to(row[:,None],(n,n)).copy()


def evolve(engine, a, baths, dt, horizon, cadence, rng_seed, field):
    ny,nx=a.shape[:2]
    if a.shape != (ny,nx,3) or baths.shape != (ny,nx) or not np.all(np.isfinite(baths)) or np.any(baths<0):
        raise ValueError('Bad bath shape or temperature')
    steps, sample = round(horizon/dt),round(cadence/dt)
    if abs(steps*dt-horizon)>1e-9 or abs(sample*dt-cadence)>1e-9 or steps%sample:
        raise ValueError('Incompatible horizon or cadence')
    with tempfile.TemporaryDirectory(prefix='spin-gradient-') as dr:
        p=Path(dr)
        np.asarray(a,dtype='<f8').tofile(p/'initial')
        np.asarray(baths,dtype='<f8').tofile(p/'temp')
        args=[engine,nx,ny,1,field,0,dt,steps,sample,rng_seed,round(dt/.001),
              MAT.exchange_mev,MAT.dmi_mev,MAT.anisotropy_mev,.1,p/'initial',p/'out','spins',p/'temp']
        subprocess.run(list(map(str,args)),check=True)
        return np.fromfile(p/'out',dtype='<f8').reshape(1+steps//sample,ny,nx,3)


def track(out,L,cadence):
    q=np.asarray([L.charge(s) for s in out])
    error=float(np.max(abs(np.linalg.norm(out,axis=-1)-1)))
    assert error < 1e-12, error
    on=loss(q,cadence)
    # Don't assign a center to a collapse or to a frame without a negative core.
    good=(np.abs(q+1)<.5) & (out[...,2].min(axis=(1,2))<0)
    # Later samples after any ambiguous core are not used for drift.
    good=np.logical_and.accumulate(good)
    ijs=np.array([center(s) for s in out[good]])
    d=np.diff(ijs,axis=0,prepend=ijs[:1])
    side=np.array([L.nx,L.ny])
    uv=np.cumsum((d+side/2)%side-side/2,axis=0)
    xy=MAT.spacing_nm*np.column_stack([uv[:,0]+uv[:,1]/2,uv[:,1]*np.sqrt(3)/2])
    trace=[dict(t_ps=round(i*cadence,8),Q=round(float(v),7),
                xy_nm=xy[i].tolist() if good[i] else None) for i,v in enumerate(q)]
    return dict(on,max_spin_norm_error=error,trace=trace)


def mean_ci(values):
    x=np.array(values)
    n=len(x)
    if not n:
        return None
    avg=x.mean(axis=0)
    half=t.ppf(.975,n-1)*x.std(axis=0,ddof=1)/np.sqrt(n) if n>1 else None
    return dict(n=n,mean_nm=avg.tolist(),ci95_nm=None if half is None else
                np.stack([avg-half,avg+half],axis=-1).tolist())


def summarize(rows):
    complete=[]
    for pack in rows:
        vals=[r['trace'][-1]['xy_nm'] for r in pack['runs']]
        if all(v is not None for v in vals):
            complete.append(np.array(vals))
    if complete:
        complete=np.array(complete)
        estimates=dict(minus=mean_ci(complete[:,0]),uniform=mean_ci(complete[:,1]),
                       plus=mean_ci(complete[:,2]),
                       odd_gradient=mean_ci((complete[:,2]-complete[:,0])/2),
                       even_gradient_minus_uniform=mean_ci((complete[:,2]+complete[:,0])/2-complete[:,1]))
    else:
        estimates={}
    return dict(complete_seed_triplets=len(complete),drift=estimates,
                losses=[dict(count=sum(p['runs'][i]['observed'] for p in rows),
                   ci95=endpoint_interval(sum(p['runs'][i]['observed'] for p in rows),len(rows)))
                        for i in range(3)])


def run(args,engine,meta):
    a,init=relaxed(args.size,args.field)
    i0,j0=center(a)
    L=TriangularLattice(args.size,args.size,True)
    cohorts=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs={}
        seeds=list(range(args.seed,args.seed+args.members))
        for dt in args.steps:
            for key in seeds[:args.fine_members if dt==.001 else len(seeds)]:
                for sign in (-1,0,1):
                    b=profile(args.size,j0,args.temperature,sign*args.amplitude)
                    jobs[dt,key,sign]=pool.submit(evolve,engine,a,b,dt,args.duration,args.cadence,key,args.field)
        for dt in args.steps:
            packs=[]
            for key in seeds[:args.fine_members if dt==.001 else len(seeds)]:
                data=[track(jobs.pop((dt,key,sign)).result(),L,args.cadence) for sign in (-1,0,1)]
                packs.append(dict(seed=key,runs=data))
                print(dt,key,[x['trace'][-1]['xy_nm'] for x in data],flush=True)
            cohorts.append(dict(dt_ps=dt,triplets=packs,summary=summarize(packs)))
    width=args.size*MAT.spacing_nm*np.sqrt(3)/2
    return dict(shape=list(a.shape[:2]),boundary='periodic',field_T=args.field,
                mean_T_K=args.temperature,bath_amplitudes_K=[-args.amplitude,0,args.amplitude],
                initial_gradient_magnitude_K_per_nm=2*np.pi*args.amplitude/width,
                gradient_axis='physical y',bath_period_nm=width,duration_ps=args.duration,
                persistence_ps=2,cadence_ps=args.cadence,initial_center_ij=[i0,j0],
                initial=init,spirit_revision=REVISION,engine=meta,cohorts=cohorts)


def compact(data):
    """Store the cadence once and use ordered rows for small, replayable data."""
    if len(data['cohorts']) == 2:
        tables=[{p['seed']:p['runs'] for p in c['triplets']} for c in data['cohorts']]
        common=tables[0].keys() & tables[1].keys()
        offsets=[abs(x-y) for k in common for i in range(3)
                 if all(tb[k][i]['trace'][-1]['xy_nm'] is not None for tb in tables)
                 for x,y in zip(*(tb[k][i]['trace'][-1]['xy_nm'] for tb in tables))]
        data['comparison'] = dict(coarse_fine_common_seed_count=len(common),
            max_matched_endpoint_coordinate_difference_nm=max(offsets,default=None))
    data['trace_columns'] = ['Q','x_nm','y_nm']
    for cohort in data['cohorts']:
        for triplet in cohort['triplets']:
            for r in triplet['runs']:
                r['trace'] = [[v['Q'], *(round(x,6) for x in v['xy_nm'])] if v['xy_nm'] is not None
                              else [v['Q'],None,None] for v in r['trace']]
    return data


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    for k,d in [('size',36),('members',10),('fine-members',4),('workers',4),('seed',230571)]:
        p.add_argument('--'+k,type=int,default=d)
    for k,d in [('field',4.),('temperature',25.),('amplitude',12.),('duration',32.),('cadence',1.)]:
        p.add_argument('--'+k,type=float,default=d)
    p.add_argument('--steps',type=float,nargs='+',choices=(.001,.002),default=(.002,.001))
    args=p.parse_args()
    if not (0<args.amplitude<args.temperature and 1<=args.fine_members<=args.members and args.duration>2):
        p.error('Need positive temperatures, horizon >2 ps, and fine-members <= members')
    with tempfile.TemporaryDirectory() as d:
        engine=Path(d)/'gradient-heun'
        data=run(args,engine,build(engine))
    args.output.write_text(json.dumps(compact(data),separators=(',',':'),allow_nan=False)+'\n')


if __name__=='__main__':
    main()
