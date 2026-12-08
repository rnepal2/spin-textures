"""Paired bath reversal, controlling the bath period separately from lattice extent."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import hashlib
import os
from pathlib import Path
import tempfile
import numpy as np
import gradient_gate
from gradient_gate import build, center, evolve, track
from thermal_gate import MAT, REVISION, relaxed
from src.atomistic import TriangularLattice

def bath_at(n, period, amp36, j0, sign):
    wave=25.+(sign*amp36*period/36)*np.sin(2*np.pi*(np.arange(n)-j0)/period)
    assert abs(wave.mean()-25.)<1e-12
    return np.repeat(wave[:,None],n,axis=1)

def experiment(n, periods, amp36, seeds, workers, out, horizon, refine):
    a, init = relaxed(n, 4.)
    i0,j0 = center(a)
    L=TriangularLattice(n,n,True)
    def bath(period, sign): return bath_at(n,period,amp36,j0,sign)
    with tempfile.TemporaryDirectory() as d, ThreadPoolExecutor(max_workers=workers) as ex:
        engine=Path(d)/'gradient'
        info=build(engine)
        tracking_hash=hashlib.sha256(Path(gradient_gate.__file__).read_bytes()).hexdigest()
        checkpoint_dir=out.parent/(out.stem+'.checkpoints')
        checkpoint_dir.mkdir(exist_ok=True)
        def task(dt,seed,period,sign):
            provenance=dict(n=n,dt_ps=dt,seed=seed,period_rows=period,sign=sign,horizon_ps=horizon,
                            field_T=4.,cadence_ps=1.,amp36_K=amp36,mean_K=25.,damping=.1,
                            material=repr(MAT),initial=init['initial_sha256'],engine=info,tracking_sha256=tracking_hash,checkpoint_schema=1)
            ck=hashlib.sha256(json.dumps(provenance,sort_keys=True).encode()).hexdigest()
            final=checkpoint_dir/(ck+'.json')
            if final.exists():
                recovered=json.loads(final.read_text())
                if recovered['provenance'] != provenance:
                    raise ValueError(f'Mismatched checkpoint {final}')
                return recovered['row']
            o=evolve(engine,a,bath(period,sign),dt,horizon,1.,seed,4.)
            r=track(o,L,1.)
            r['trace']=[[v['Q'], *(round(x,6) for x in v['xy_nm'])] if v['xy_nm'] is not None else [v['Q'],None,None] for v in r['trace']]
            tmp=final.with_name(f'.{final.name}.{os.getpid()}.tmp')
            tmp.write_text(json.dumps(dict(provenance=provenance,row=r),separators=(',',':'),allow_nan=False))
            tmp.replace(final)
            return r
        futures={}
        for dt, K in ((.002,len(seeds)),(.001,refine)):
            for seed in seeds[:K]:
                for sign,pp in ((0,[periods[0]]),(-1,periods),(1,periods)):
                    for period in pp:
                        key=dt,seed,0 if sign==0 else period,sign
                        futures[key]=ex.submit(task,dt,seed,period,sign)
        rows=[]
        for key, f in futures.items():
            row=dict(dt_ps=key[0],seed=key[1],period_rows=key[2],sign=key[3],**f.result())
            print(n,key,row['trace'][-1],flush=True)
            rows.append(row)
        result=dict(size=n,periods=periods,amp36_K=amp36,mean_K=25.,field_T=4.,
                    slope_K_nm=2*np.pi*amp36/(36*MAT.spacing_nm*np.sqrt(3)/2),
                    duration_ps=horizon,cadence_ps=1.,persistence_ps=2.,start_center_primitive=[i0,j0],
                    model=dict(spirit_revision=REVISION,damping=.1,engine=info,initial=init),rows=rows)
        outfile=out.with_suffix('.tmp')
        outfile.write_text(json.dumps(result,separators=(',',':'),allow_nan=False)+'\n')
        outfile.replace(out)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--size',type=int,required=True)
    p.add_argument('--periods',type=int,nargs='+',required=True)
    p.add_argument('--seed',type=int,default=246801)
    p.add_argument('--seeds',type=int,default=16)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--amp36',type=float,default=3.)
    p.add_argument('--horizon',type=float,default=40.)
    p.add_argument('--refine',type=int,default=0)
    a=p.parse_args()
    if any(a.size%x or not 0 < a.amp36*x/36 < 25 for x in a.periods): p.error('Use commensurate periods with positive temperature')
    experiment(a.size,a.periods,a.amp36,list(range(a.seed,a.seed+a.seeds)),a.workers,a.out,a.horizon,a.refine)
if __name__=='__main__': main()
