"""Refine one pure-Rashba candidate and save states for off-grid spectrum checks."""
import argparse, json, os, sys
from pathlib import Path
import numpy as np
sys.path.insert(0,os.environ.get('SPIN_PHASE_SOURCE', str(Path(__file__).resolve().parents[2])))
from flight_phase_affine import AffineCell
from phase_relaxation import normalize, upsample

def main(p):
    out=p.out
    rows=[]; s=None
    for n in p.grids:
        c=AffineCell(n,p.kind,'rashba',p.repeat,p.orientation)
        if s is None:
            s=upsample(np.load(p.start)["s"],n) if p.start else c.seed(p.bias)
            s=normalize(s+p.noise*np.random.default_rng(p.seed).normal(size=s.shape))[0]
        else: s=upsample(s,n)
        s,r=c.optimize(s,1.5,p.field,iterations=p.iterations)
        high=AffineCell(n*2+1,p.kind,'rashba',p.repeat,p.orientation)
        r.update(n=n,offgrid_energy=high.evaluate(upsample(s,n*2+1),1.5,p.field,False)[0])
        rows.append(r)
        np.savez_compressed(out.with_name(f'{out.stem}-n{n}.npz'),s=s)
        tmp=out.with_suffix('.tmp')
        tmp.write_text(json.dumps({'a':1.5,'h':p.field,'kind':p.kind,'repeat':p.repeat,'seed':p.seed,'orientation':p.orientation,'rows':rows},indent=2,allow_nan=False))
        tmp.replace(out)
        print(n,r['energy'],r['offgrid_energy'],r['max_tangent'],r['message'], flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('out',type=Path);p.add_argument('--kind',choices=('SC','SkX'),default='SkX')
    p.add_argument('--repeat',type=int,default=1);p.add_argument('--bias',type=float,default=-.55)
    p.add_argument('--noise',type=float,default=.002);p.add_argument('--seed',type=int,default=52161)
    p.add_argument('--orientation',type=float,default=0)
    p.add_argument('--grids',nargs='+',type=int,default=[37,49,65,81]);p.add_argument('--field',type=float,default=1.4)
    p.add_argument('--start',type=Path); p.add_argument('--iterations',type=int,default=3400)
    main(p.parse_args())
