"""Sparse matched field/torque atlas. No interpolation or lab calibration."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor, as_completed
from itertools import product
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from current_gate import ALPHA, BIAS, MAT, boundary_q, cycmean, setup, triangle_q
from src.atomistic import TriangularLattice
from thermal_gate import build, endpoint_interval, loss

PEAKS = (4., 6., 8.)
TORQUES = (0., .3, 1.)
TEMPS = (0, 20, 40)
PULSE, RECOVERY, CADENCE = 36., 80., .4
COLUMNS = ("t_ps", "Q", "flux", "balance", "dx_nm", "dy_nm", "edge_nm")


def pulse(engine, start, lattice, peak, torque, temperature, seed, dt=.002,
          horizon=PULSE+RECOVERY, pulse_end=PULSE, cadence=CADENCE):
    aligned = lambda t: round(t/dt)
    if any(not np.isclose(aligned(t)*dt,t,rtol=0,atol=1e-10)
           for t in (horizon,pulse_end,cadence)):
        raise ValueError("pulse, horizon and cadence must align to dt")
    with tempfile.TemporaryDirectory(prefix="spin-atlas-") as tmp:
        initial, trace = Path(tmp)/"start.bin",Path(tmp)/"trace.bin"
        np.asarray(start,dtype="<f8").tofile(initial)
        args = [engine,lattice.nx,lattice.ny,int(lattice.periodic[1]),BIAS,temperature,dt,
                aligned(horizon),aligned(cadence),seed,2 if dt==.002 else 1,
                MAT.exchange_mev,MAT.dmi_mev,MAT.anisotropy_mev,ALPHA,
                initial,trace,"spins",aligned(pulse_end),peak,torque]
        subprocess.run(list(map(str,args)),check=True)
        return np.fromfile(trace,dtype="<f8").reshape(-1,*start.shape)


def summarize(frames,L):
    rows=[]; flux=0.; previous=None
    j,i=np.indices((L.ny,L.nx))
    # Positive localized down-spin weight tracks the core; at finite T use only
    # sites in the lower hemisphere to exclude the many weak bath fluctuations.
    for k,a in enumerate(frames):
        q=L.charge(a)
        if previous is not None and not L.periodic[1]:
            flux+=boundary_q(previous,a)
        previous=a
        w=np.maximum(-a[...,2],0)**2
        if abs(q)>=.5 and w.sum()>0:
            ci=cycmean(i,w,L.nx)
            cj=cycmean(j,w,L.ny) if L.periodic[1] else float((j*w).sum()/w.sum())
            if k==0: i0,j0=ci,cj
            dx=(ci-i0+L.nx/2)%L.nx-L.nx/2
            dy=cj-j0
            if L.periodic[1]: dy=(dy+L.ny/2)%L.ny-L.ny/2
            edge=None if L.periodic[1] else min(cj,L.ny-1-cj)*MAT.spacing_nm*np.sqrt(3)/2
            xy=[MAT.spacing_nm*(dx+dy/2),MAT.spacing_nm*dy*np.sqrt(3)/2,edge]
        else:
            xy=[None,None,None]
        rows.append([k*CADENCE,q,flux,q-(rows[0][1] if rows else q)+flux,*xy])
    err=float(np.max(np.abs(np.linalg.norm(frames,axis=-1)-1)))
    if not np.isfinite(err) or err>1e-12:
        raise AssertionError(f"Spin norm {err}")
    return dict(classify(rows),max_unit_norm_error=err,trace=rows)


def classify(rows):
    """Use 2 ps persistence for onset, then audit a settled route at recovery end."""
    event=loss([r[1] for r in rows],CADENCE)
    end=rows[-1-round(4/CADENCE):]
    settled=all(abs(r[1]) < .25 for r in end)
    if event["observed"]:
        k=round(event["time_ps"]/CADENCE)
        event["first_loss_flux"]=rows[k][2]
        if settled and all(abs(r[2]+1)<.25 and abs(r[3])<.25 for r in end):
            outcome="edge"
        elif settled and all(abs(r[2])<.25 and abs(r[3]-1)<.25 for r in end):
            outcome="interior"
        else:
            outcome="unresolved-loss"
    else:
        same_sector=all(abs(r[1]+1)<.35 and abs(r[3])<.35 for r in end)
        outcome="retained" if same_sector else "unresolved-late"
    return dict(outcome=outcome,event=event)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("--workers",type=int,default=7)
    p.add_argument("--members",type=int,default=2)
    p.add_argument("--controls",action="store_true")
    p.add_argument("--controls-only",action="store_true")
    p.add_argument("--temperatures",type=int,nargs="+",default=TEMPS)
    opt=p.parse_args()
    temps=tuple(opt.temperatures)
    if len(set(temps))!=len(temps) or min(temps)<0: p.error("use distinct nonnegative temperatures")
    opt.out.mkdir(parents=True,exist_ok=True)
    cases=[(48,False,field,torque,temp,(870111+k if temp else 0),.002)
           for field,torque,temp in product(PEAKS,TORQUES,temps)
           for k in range(opt.members if temp else 1)]
    if opt.controls_only:
        cases=[]
    if opt.controls or opt.controls_only:
        cases += [(48,True,b,w,t,870111 if t else 0,.002)
                  for b,w in ((4.,1.),(8.,0.),(6.,.3))
                  for t in temps]
        cases += [(n,False,b,w,t,870111 if t else 0,dt)
                  for n,dt in ((48,.001),(64,.002))
                  for b,w in ((4.,1.),(8.,0.),(6.,.3))
                  for t in temps]
    starts={}
    for n,periodic,*_ in sorted({(c[0],c[1]) for c in cases}):
        L=TriangularLattice(48,n,(True,periodic))
        a,b,info=setup(L)
        starts[n,periodic]=(L,a)
        for name,arr in (("start",a),("background",b)):
            np.save(opt.out/f"{name}-{n}-{int(periodic)}.npy",arr)
        info["initial_sha256"]=hashlib.sha256(a.astype("<f8").tobytes()).hexdigest()
        (opt.out/f"initial-{n}-{int(periodic)}.json").write_text(json.dumps(info)+"\n")
    exe=opt.out/"pulse-engine"
    meta=build(exe)
    (opt.out/"protocol.json").write_text(json.dumps(dict(peak_B_T=PEAKS,torque_equivalent_T=TORQUES,
             temperature_K=temps,pulse_ps=PULSE,recovery_ps=RECOVERY,cadence_ps=CADENCE,
             requested_members=opt.members,cases=cases,columns=COLUMNS,engine=meta),indent=2)+"\n")
    def run(c):
        n,periodic,b,w,t,seed,dt=c
        dst=opt.out/f"case-{n}-{int(periodic)}-{b:g}-{w:g}-{t}-{seed}-{dt:g}.json"
        if dst.exists(): return
        L,a=starts[n,periodic]
        frames=pulse(exe,a,L,b,w,t,seed,dt)
        d=summarize(frames,L)
        if n==48 and dt==.002 and seed in (0,870111) and (b,w) in ((4.,1.),(6.,.3),(8.,0.)):
            np.savez_compressed(dst.with_suffix(".npz"),spins=frames[::2].astype(np.float32),
                                time_ps=np.arange(len(frames))[::2]*CADENCE)
        tmp=dst.with_suffix(".tmp")
        tmp.write_text(json.dumps(dict(case=c,**d),allow_nan=False,separators=(",",":"))+"\n")
        tmp.replace(dst)
        print(c,d["outcome"],d["event"],flush=True)
    # Prioritize the comparison triplets so the earliest results span all T.
    with ThreadPoolExecutor(max_workers=opt.workers) as pool:
        for f in as_completed([pool.submit(run,c) for c in cases]): f.result()


if __name__=="__main__":
    main()
