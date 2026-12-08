"""Spot checks for the Fig. 6/9 DMI tensors with a free spiral propagation direction."""
import json,argparse
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize
from scan import tensor,TAU,two,normalize,uniform,AffineCell

def one_eval(m,T,a,h):
    k=(TAU*np.fft.fftfreq(len(m),d=1/len(m)))[:,None]
    w=np.fft.fft(m,axis=0)
    dm=np.fft.ifft(1j*k*w,axis=0).real
    J=.5*np.mean(np.sum(dm*dm,axis=1))
    c=np.cross(m,dm).mean(axis=0)
    p=-T.T @ c / (2*J) if J>1e-24 else np.zeros(2)
    z=m[:,2]
    f=(p@p)*J+p@(T.T@c)+(a*z*z+h*z).mean()
    g=(p@p)*np.fft.ifft(k*k*w,axis=0).real+2*np.cross(dm,T@p)
    g[:,2]+=2*a*z+h
    return f,g,p

def one_fit(m,T,a,h):
    def grad(x):
        s,r=normalize(x.reshape(m.shape))
        f,g,_=one_eval(s,T,a,h)
        gt=g-(g*s).sum(axis=1,keepdims=True)*s
        return f,(gt/r/len(s)).ravel()
    fit=minimize(grad,m.ravel(),jac=True,method='L-BFGS-B',
                 options=dict(maxiter=1700,gtol=1e-10,ftol=2e-15))
    s=normalize(fit.x.reshape(m.shape))[0]
    f,g,p=one_eval(s,T,a,h)
    gt=g-(g*s).sum(axis=1,keepdims=True)*s
    norm=float(np.linalg.norm(p))
    return dict(f=float(f),pitch=1/norm if norm>1e-10 else None,
                tangent=float(np.max(np.linalg.norm(gt,axis=1))),p=p.tolist())

def check(args):
    model,a,h=args
    T=tensor(model)
    z=uniform(a,h)['mean_nz'];y=np.sqrt(max(0,1-z*z));s=np.linspace(0,TAU,129,endpoint=False)
    spiral=[]
    for rot in (0,np.pi/2):
        R=np.array([[np.cos(rot),-np.sin(rot),0],[np.sin(rot),np.cos(rot),0],[0,0,1]])
        for m in (np.c_[np.sin(s),0*s,-np.cos(s)], np.array([0.,y,z])+.35*np.c_[np.cos(s),z*np.sin(s),-y*np.sin(s)]):
            spiral.append(one_fit(normalize(m@R.T)[0],T,a,h))
    cand=[]
    for kind in ('SC','SkX'):
        for b,orientation in ((-.55,0),(-1.35,30),(-.55,60)):
            init=AffineCell(27,kind,model,1,orientation).seed(b)
            p,u=two(a,h,kind,27,1300,b,old=init,model=model)
            q,_=two(a,h,kind,35,1700,b,old=u if p['quad_delta']<1e-3 else AffineCell(35,kind,model,1,orientation).seed(b),model=model)
            q.update(orientation=orientation,grid_delta=abs(q['f']-p['f']),
                     accepted=bool(q['quad_delta']<2e-7 and q['tangent']<6e-4 and abs(q['q'])>.5 and min(q['sv'])>.16 and abs(q['f']-p['f'])<2e-5))
            cand.append(q)
    data=dict(model=model,a=a,h=h,spirals=spiral,uniform=uniform(a,h),two=cand)
    f=Path(__file__).parent/'run-asymmetric'; f.mkdir(exist_ok=True)
    (f/f'{model}_{a:.3f}_{h:.3f}.json').write_text(json.dumps(data,allow_nan=False)+'\n')
    print(args,[(v['family'],v['seed'],round(v['f'],9)) for v in cand if v['accepted']],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);v=p.parse_args()
    points=[('mixed_5_to_1',a,h) for a,h in [(.4,1.2),(.6,1.3),(.6,1.25),(.6,1.35)]]
    points += [('tilted_atan_0p1',a,h) for a,h in [(1.3,1.5),(1.5,1.),(1.5,1.4)]]
    with ProcessPoolExecutor(v.workers) as ex:
        list(ex.map(check,points))
