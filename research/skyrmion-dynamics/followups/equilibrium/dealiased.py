"""Oversampled variational relaxation at the Fig. 5 coordinates."""
import argparse,json
import numpy as np
from scipy.optimize import minimize
from scipy.signal import resample
from pathlib import Path
from extend import AffineCell,normalize

def interp(s,n):
    return resample(resample(s,n,axis=0),n,axis=1)

def obj(x,n,cell):
    z=interp(x.reshape(n,n,3),cell.n)
    s,r=normalize(z)
    f,g,_=cell.evaluate(s,1.5,1.4)
    tangent=(g-(g*s).sum(axis=-1,keepdims=True)*s)/r
    return f,(interp(tangent,n)/n**2).ravel()

def runs(kind,out,grid,seed,repeat):
    prep=AffineCell(grid,kind,'rashba',repeat,30)
    rng=np.random.default_rng(seed)
    s=prep.seed(-.55)
    s=normalize(s+.002*rng.normal(size=s.shape))[0]
    x=s.ravel()
    cell=AffineCell(2*grid+1,kind,'rashba',repeat,30)
    v=rng.normal(size=x.shape); v/=np.linalg.norm(v)
    d0=np.dot(obj(x,grid,cell)[1],v)
    eps=1e-5
    d1=(obj(x+eps*v,grid,cell)[0]-obj(x-eps*v,grid,cell)[0])/(2*eps)
    assert abs(d0-d1)<1e-8,(d0,d1)
    def cb(state):
        cb.count+=1
        if cb.count%150==0: print(cb.count,obj(state,grid,cell)[0],flush=True)
    cb.count=0
    fit=minimize(obj,x,args=(grid,cell),jac=True,method='L-BFGS-B',callback=cb,
                 options=dict(maxiter=2200,ftol=2e-14,gtol=1e-8,maxcor=14,maxls=30))
    m=normalize(interp(fit.x.reshape(grid,grid,3),cell.n))[0]
    r=cell.report(m.ravel(),1.5,1.4)
    probe=AffineCell(3*grid+4,kind,'rashba',repeat,30)
    r2=probe.report(normalize(interp(fit.x.reshape(grid,grid,3),probe.n))[0].ravel(),1.5,1.4)
    r.update(grid=grid,quad=cell.n,other_quad=probe.n,other_quad_energy=r2['energy'],
             other_quad_tangent=r2['max_tangent'],kind=kind,seed=seed,repeat=repeat,
             iteration=fit.nit,discrete_optimality=float(np.abs(fit.jac).max()),
             gradient_difference=abs(d0-d1),optimizer_converged=bool(fit.success),optimizer_message=str(fit.message),
             other_quad_charge=r2['physical_charge'])
    out.write_text(json.dumps(r,indent=2,allow_nan=False))
    np.savez_compressed(out.with_suffix('.npz'),s=m)
    print(r['energy'],r2['energy'],r2['max_tangent'],fit.message,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--grid',type=int,default=25)
    p.add_argument('--seed',type=int,default=28191)
    p.add_argument('--repeat',type=int,default=1)
    p.add_argument('--kind',required=True,choices=('SC','SkX'))
    p.add_argument('out',type=Path)
    v=p.parse_args(); runs(v.kind,v.out,v.grid,v.seed,v.repeat)
