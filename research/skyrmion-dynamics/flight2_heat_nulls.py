"""Uniform-temperature periodic controls started without a skyrmion."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np

from flight2_heat_run import HORIZON, CADENCE, spec
from thermal_gate import build, evolve
from src.atomistic import TriangularLattice


def main(output, raw, temperature):
    n=48
    lattice=TriangularLattice(n,n,True)
    spins=np.zeros((n,n,3))
    spins[:,:,2]=1.
    if raw:
        raw.mkdir(parents=True,exist_ok=True)
    rows=[]
    with tempfile.TemporaryDirectory() as temp:
        engine=Path(temp)/'heun'
        metadata=build(engine)
        for b in (6.,8.):
            for j in range(4):
                key=19600000+int(b)*100+j+int(60-temperature)*100000
                path=raw/f'periodic-hot-FM-{b:g}T-{key}.npz' if raw else None
                if path and path.exists():
                    with np.load(path) as previous:
                        a=previous['spins']
                else:
                    a=evolve(engine,spins,field=b,temperature=temperature,dt=.002,horizon=HORIZON,
                             cadence=CADENCE,rng_seed=key,noise_substeps=2)
                    if path:
                        alternate=path.with_suffix('.tmp.npz')
                        np.savez_compressed(alternate,spins=a,time_ps=np.arange(len(a))*CADENCE)
                        alternate.replace(path)
                if a.shape != (round(HORIZON/CADENCE)+1,n,n,3) or not np.array_equal(a[0],spins):
                    raise ValueError('bad or incompatible raw control file')
                qs=[float(lattice.charge(x)) for x in a]
                norm=float(np.max(np.abs(np.linalg.norm(a,axis=-1)-1.)))
                if not np.isfinite(qs).all() or not np.isfinite(norm) or norm>1e-12:
                    raise ValueError('bad control data')
                rows.append(dict(field_T=b,temp_K=temperature,seed=key,spins_below_plane=[int(np.sum(x[...,2]<0)) for x in a],
                                 population_magnetization_z=a.mean(axis=(1,2))[:,2].tolist(),
                                 Q=qs,max_norm_error=norm))
                print(b,key,max(abs(x) for x in qs),flush=True)
    output.write_text(json.dumps(dict(spec(),starting_state='uniform +z ferromagnet',engine=metadata,runs=rows,
                                     initialization='uniform +z at fixed field; instantaneous uniform thermal-noise switch at t=0'),
                                 separators=(',',':'),allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('--raw-dir',type=Path)
    p.add_argument('--temperature',type=float,choices=(40.,60.),default=60.)
    a=p.parse_args()
    main(a.output,a.raw_dir,a.temperature)
