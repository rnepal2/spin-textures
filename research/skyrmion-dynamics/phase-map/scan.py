"""Periodic Eq. (3) ground-state candidates for the pure Rashba continuum model.
Independent square, triangular, winding and tilted-wave seeds; no inference
about material switching fields or global minima outside the tested families.
"""
from pathlib import Path
import json,sys,os,argparse
import numpy as np
from scipy.optimize import minimize
from scipy.signal import resample
from functools import partial
from concurrent.futures import ProcessPoolExecutor
HERE=Path(__file__).resolve().parent
if (HERE.parent/'followups/equilibrium').is_dir():
    os.environ.setdefault('SPIN_PHASE_SOURCE',str(HERE.parent))
    sys.path.insert(0,str(HERE.parent/'followups/equilibrium'))
else:
    sys.path.insert(0,str(HERE.parent/'flight3-equilibrium'))
from extend import AffineCell, normalize
from one_dim import min1, tensor, uniform, TAU

def interp(s,n):
    return resample(resample(s,n,axis=0),n,axis=1)

def fg(x,n,cell,a,h):
    m,r=normalize(interp(x.reshape(n,n,3),cell.n))
    f,g,_=cell.evaluate(m,a,h)
    g=(g-(g*m).sum(axis=-1,keepdims=True)*m)/r
    return f,(interp(g,n)/n**2).ravel()

def stats(m,cell,a,h):
    # Stable for rank-one as well as 2-D cells; no geometry division by zero.
    E,g,(A,*_)=cell.evaluate(m,a,h)
    gt=np.linalg.norm(g-(g*m).sum(axis=-1,keepdims=True)*m,axis=-1).max()
    sv=np.linalg.svd(A,compute_uv=False)
    q=float(np.sign(np.linalg.det(A))*__import__('phase_relaxation').q_periodic(m))
    f=np.fft.fft2(m-m.mean(axis=(0,1)),axes=(0,1))
    P=(abs(f)**2).sum(axis=-1); N=len(m)
    modes=[(float(P[i,j]), A @ [TAU*j/cell.x_range,TAU*i/cell.y_range])
           for i in range(-(N//2),N//2+1) for j in range(0,N//2+1) if j>0 or i>0]
    modes.sort(key=lambda p:-p[0])
    norm=modes[0][0]; angles=[]; mags=[]
    for p,k in modes[:4]:
        if p < .2*norm or np.linalg.norm(k)<1e-10: break
        angles.append(np.arctan2(k[1],k[0])%np.pi)
        mags.append(np.linalg.norm(k))
    angles=np.sort(angles)
    gaps=np.diff(np.r_[angles,angles[:1]+np.pi])*180/np.pi
    lab='other'
    if norm<1e-8: lab='uniform'
    elif sv[-1]<.16 or abs(q)<.5: lab='modulated'
    elif len(gaps)==2 and np.max(abs(gaps-90))<4 and max(mags)/min(mags)<1.07: lab='square'
    elif len(gaps)==3 and np.max(abs(gaps-60))<5 and max(mags)/min(mags)<1.12: lab='triangular'
    return dict(f=E,tangent=float(gt),sv=sv.tolist(),q=q,family=lab,gaps=gaps.tolist())

def two(a,h,kind,n,n2,bias,rep=1,old=None,model='rashba'):
    prep=AffineCell(n,kind,model,rep,0)
    seed=prep.seed(bias) if old is None else interp(old,n)
    cell=AffineCell(2*n+1,kind,model,rep,0)
    check=AffineCell(3*n+2 if n%2 else 3*n+1,kind,model,rep,0)
    fit=minimize(fg,seed.ravel(),args=(n,cell,a,h),jac=True,method='L-BFGS-B',
                 options=dict(maxiter=n2,ftol=2e-14 if n>=37 else 2e-13,gtol=1e-9 if n>=37 else 2e-8,maxcor=12,maxls=26))
    raw=fit.x.reshape(n,n,3)
    d=stats(normalize(interp(raw,check.n))[0],check,a,h)
    d.update(seed=kind,bias=bias,n=n,fit_f=fit.fun,iterations=fit.nit,converged=bool(fit.success),
             quad_delta=abs(d['f']-fit.fun))
    return d,raw

def one(a,h):
    d=tensor('rashba')[:,0]; u=uniform(a,h); z=u['mean_nz']; y=np.sqrt(max(0,1-z*z))
    p=TAU*np.arange(65)/65
    results=[]
    for start in (np.c_[np.sin(p),0*p,-np.cos(p)],*[np.array([0.,y,z])+amp*np.c_[np.cos(p),z*np.sin(p),-y*np.sin(p)] for amp in (.16,.65)]):
        s,r=min1(normalize(start)[0],a,h,d)
        if r['pitch'] is None or r['energy']>=u['energy']-1e-9: continue
        _,v=min1(normalize(resample(s,129,axis=0))[0],a,h,d)
        results.append(dict(f=v['energy'],family='spiral',tangent=v['max_tangent'],tail=v['tail'],grid_delta=abs(r['energy']-v['energy']),pitch=v['pitch'],accepted=bool(v['success'] and v['max_tangent']<2e-5 and v['tail']<1e-8 and abs(r['energy']-v['energy'])<1e-6)))
    return dict(f=u['energy'],family='uniform'),sorted(results,key=lambda x:x['f'])

OUT=Path(__file__).parent/'run'

def compute(task):
    a,h,fine=task
    leaf=OUT/f'a{a:+.5f}_h{h:.5f}'
    target=Path(str(leaf)+('.fine.json' if fine else '.json'))
    if target.exists(): return
    u,one_d=one(a,h)
    cases=[]
    for kind in ('SC','SkX'):
        for b in (-.55,-1.35):
            p,m=two(a,h,kind,17,650,b)
            if fine or (p['f']<min([u['f'],*[x['f'] for x in one_d]])+.003 and abs(p['q'])>.5):
                q,m=two(a,h,kind,29,1400,b,old=m if not fine or p['quad_delta']<.001 else None)
                q['grid_delta']=abs(q['f']-p['f'])
                if fine:
                    v,m=two(a,h,kind,37,1700,b,old=m if q['quad_delta']<.001 else None)
                    v['grid_delta']=abs(v['f']-q['f']);q=v
                p=q
            p['accepted']=bool(p['family'] in ('square','triangular','other') and abs(p['q'])>.5 and min(p['sv'])>.16 and p['tangent']<3e-4 and p['quad_delta']<2e-7 and p.get('grid_delta',1)<2e-5)
            cases.append(p)
    output=dict(a=a,h=h,uniform=u,one=one_d,two=cases)
    tmp=target.with_suffix('.tmp')
    tmp.write_text(json.dumps(output,allow_nan=False)+'\n')
    tmp.replace(target)
    # Report progress one line per point.
    candidates=[u]+[x for x in one_d+cases if x.get('accepted')]
    print(a,h,[(x['family'],round(x['f'],7)) for x in sorted(candidates,key=lambda x:x['f'])[:3]],flush=True)
    return output

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=7);parser.add_argument('--points');parser.add_argument('--fine',action='store_true')
    opt=parser.parse_args()
    points=json.loads(Path(opt.points).read_text()) if opt.points else []
    with ProcessPoolExecutor(opt.workers) as pool:
        list(pool.map(compute,[(a,h,opt.fine) for a,h in points]))
