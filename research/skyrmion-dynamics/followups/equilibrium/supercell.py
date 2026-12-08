"""Test a diagonal square supercell and a doubled-x supercell at Fig. 5."""
from pathlib import Path
import argparse,json,numpy as np
from scipy.ndimage import map_coordinates
from extend import AffineCell,normalize,upsample
D=Path(__file__).parent

def main(out, structure, noise, seed):
    base=AffineCell(37,'SC','rashba')
    s,_=base.optimize(base.seed(-.55),1.5,1.4,iterations=1800)
    rng=np.random.default_rng(seed)
    records=[]
    options=(('diag','SkX',1),('x2','SC',2))
    name,kind,repeat=next(x for x in options if x[0]==structure)
    for i,n in enumerate((49,65)):
        cell=AffineCell(n,kind,'rashba',repeat)
        if i==0:
            y,x=np.meshgrid(np.arange(n)/n,np.arange(n)/n,indexing='ij')
            x0,y0=(x+y, x-y) if structure=='diag' else (2*x,y)
            s=np.dstack([map_coordinates(s[:,:,j],37*np.stack((y0,x0)),order=5,mode='grid-wrap') for j in range(3)])
            s=normalize(s+noise*rng.normal(size=s.shape))[0]
        else: s=upsample(s,n)
        # Relax with symmetry broken by reproducible perturbation; cell free.
        s,r=cell.optimize(s,1.5,1.4,iterations=2800)
        high=AffineCell(2*n+1,kind,'rashba',repeat)
        r.update(n=n,offgrid_energy=high.evaluate(upsample(s,2*n+1),1.5,1.4,False)[0])
        records.append(r)
        out.write_text(json.dumps(dict(a=1.5,h=1.4,structure=structure,kind=kind,seed=seed,noise=noise,rows=records),indent=2,allow_nan=False))
        print(n,r['energy'],r['offgrid_energy'],r['max_tangent'],r['physical_charge'],flush=True)
    np.savez_compressed(out.with_suffix('.npz'),s=s)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    p.add_argument('--structure',choices=('diag','x2'),default='x2')
    p.add_argument('--noise',type=float,default=.01);p.add_argument('--seed',type=int,default=151004262)
    args=p.parse_args();main(args.out,args.structure,args.noise,args.seed)
