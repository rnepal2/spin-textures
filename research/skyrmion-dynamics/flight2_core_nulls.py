"""Generate matched zero-skyrmion control spin histories."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from src.atomistic import TriangularLattice
from stability_atlas_pilot import pulse, build

def main(out, parent):
    out.mkdir(exist_ok=True, parents=True)
    eng = out / 'pulse-engine'
    build(eng)
    cases = [(0,6,.3,40), (0,6,.3,30), (1,6,.3,30), (1,6,.3,40),
             (0,4,1,40), (0,8,0,40), (1,8,0,40)]
    def run(c):
        per,b,w,t=c
        label = f'{per}-{b:g}-{w:g}-{t}'
        background = np.load(parent / ('stability-atlas-controls' if per else 'stability-atlas-pilot') / f'background-48-{per}.npy')
        lat = TriangularLattice(48,48,(True,bool(per)))
        spins = pulse(eng, background, lat, b,w,t,870111)
        np.savez_compressed(out / f'null-{label}.npz',
                            spins=spins.astype(np.float32), time_ps=.4*np.arange(len(spins)))
        print(label, flush=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(run, cases))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out', type=Path)
    p.add_argument('parent', type=Path)
    a=p.parse_args()
    main(a.out,a.parent)
