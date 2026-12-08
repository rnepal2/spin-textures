"""Compare whole-box and negative-core centroid definitions on matched repeats."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import tempfile
import numpy as np
from gradient_gate import build, center, evolve, track
from run import bath_at
from thermal_gate import MAT, relaxed
from src.atomistic import TriangularLattice

def xy_from_negative_core(spins):
    """Periodic circular mean, excluding all spins with m_z >= 0."""
    w=np.maximum(-spins[...,2],0.)**2
    t,ny,nx=w.shape
    assert (w.sum((1,2))>0).all()
    ij=[]
    for N,marginal in ((nx,w.sum(axis=1)),(ny,w.sum(axis=2))):
        moment=marginal@np.exp(2j*np.pi*np.arange(N)/N)
        # Track only a compact single core, not a delocalized second feature.
        coherence=np.abs(moment)/marginal.sum(axis=1)
        assert coherence.min()>.6
        ij.append(np.unwrap(np.angle(moment))*N/(2*np.pi))
    u,v=ij[0]-ij[0][0],ij[1]-ij[1][0]
    return MAT.spacing_nm*np.stack([u+v/2,np.sqrt(3)/2*v],axis=1)

def main():
    p=Path(__file__).parent
    a,init=relaxed(72,4.)
    L=TriangularLattice(72,72,True)
    _,j0=center(a)
    entries=[(s,w,k) for s in range(246801,246806) for w,k in [(36,-1),(36,1),(72,-1),(72,1)]]
    with tempfile.TemporaryDirectory() as d, ThreadPoolExecutor(max_workers=2) as ex:
        engine=Path(d)/'grad'
        meta=build(engine)
        def replay(seed,period,sign):
            dest=p/f'local-audit-checkpoint-{seed}-{period}-{sign}.json'
            if dest.exists():
                out=json.loads(dest.read_text())
                assert out['initial_sha256']==init['initial_sha256'] and out['engine_sha256']==meta['sha256']
                return out
            o=evolve(engine,a,bath_at(72,period,3.,j0,sign),.002,40.,1.,seed,4.)
            standard=track(o,L,1.)
            assert not standard['observed']
            assert all(g['Q']==-1. and g['xy_nm'] is not None for g in standard['trace'])
            local=xy_from_negative_core(o)
            out=dict(seed=seed,period=period,sign=sign,initial_sha256=init['initial_sha256'],engine_sha256=meta['sha256'],
                     whole_box_xy_nm=[g['xy_nm'] for g in standard['trace']],negative_core_xy_nm=local.tolist())
            tmp=dest.with_suffix('.tmp')
            tmp.write_text(json.dumps(out,allow_nan=False,separators=(',',':')))
            tmp.replace(dest)
            print(seed,period,sign,local[-1],flush=True)
            return out
        # Zip entries into positional argument columns for executor.map.
        rows=list(ex.map(replay,*zip(*entries)))
    out=p/'local-audit.json'
    out.write_text(json.dumps(rows,separators=(',',':'),allow_nan=False)+'\n')

if __name__=='__main__': main()
