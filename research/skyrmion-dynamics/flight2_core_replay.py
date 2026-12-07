"""Matched replication of onset intervals with more saved frames and finer integration."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import numpy as np
from src.atomistic import TriangularLattice
from stability_atlas_pilot import pulse, build

def main(out,parent,seed2=False):
    out.mkdir(exist_ok=True,parents=True)
    eng=out/'pulse-engine'
    meta=build(eng)
    (out/'engine.json').write_text(json.dumps(meta)+'\n')
    primary=[(0,6,.3,40,.002,36.), (0,6,.3,40,.001,36.),
             (0,8,0,40,.002,36.), (0,8,0,40,.001,36.),
             (1,6,.3,40,.002,36.), (1,8,0,40,.002,36.),
             (0,6,.3,30,.002,36.), (1,6,.3,30,.002,36.),
             (1,4,1,40,.002,36.)]
    primary=[(*c,870111) for c in primary]
    if seed2:
        primary=[(0,b,w,40,.002,8.,870112) for b,w in ((6,.3),(8,0))]
    def run(c):
        per,b,w,t,dt,pulse_end,seed=c
        f=out/f'case-48-{per}-{b:g}-{w:g}-{t}-{seed}-{dt:g}-onset.npz'
        if f.exists(): return
        start=np.load(parent / ('stability-atlas-controls' if per else 'stability-atlas-pilot') / f'start-48-{per}.npy')
        L=TriangularLattice(48,48,(True,bool(per)))
        cadence=.2
        spins=pulse(eng,start,L,b,w,t,seed,dt,horizon=pulse_end,
                     pulse_end=pulse_end,cadence=cadence)
        np.savez_compressed(f,spins=spins.astype(np.float32),time_ps=cadence*np.arange(len(spins)))
        print(f.name,flush=True)
    with ThreadPoolExecutor(max_workers=1 if seed2 else 2) as pool:
        list(pool.map(run,primary))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('parent',type=Path)
    p.add_argument("--seed2",action="store_true",help="run only two 8 ps independent-seed checks")
    a=p.parse_args()
    main(a.out,a.parent,a.seed2)
