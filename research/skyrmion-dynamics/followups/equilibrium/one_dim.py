"""Free-profile 1-D periodic witnesses for the continuum Eq. (3) model."""
import json, os, sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.signal import resample
sys.path.insert(0,os.environ.get('SPIN_PHASE_SOURCE', str(Path(__file__).resolve().parents[2])))
from phase_relaxation import normalize
from phase_reference import cycloid, cone_x, uniform, tensor, TAU

def obj(s, a, h, d, grad=True):
    n=len(s); k=(TAU*np.fft.fftfreq(n,d=1/n))[:,None]; w=np.fft.fft(s,axis=0)
    d1=np.fft.ifft(1j*k*w,axis=0).real
    J=.5*np.mean(np.sum(d1**2,axis=1)); D=np.mean(np.cross(s,d1)@d)
    scale=float(np.clip(-D/(2*J),-.25,.25)) if J>1e-24 else 0.
    e=scale**2*J+scale*D+np.mean(a*s[:,2]**2+h*s[:,2])
    if not grad: return e,scale
    g=scale**2*np.fft.ifft(k*k*w,axis=0).real+2*scale*np.cross(d1,d)
    g[:,2]+=2*a*s[:,2]+h
    return float(e),g,float(scale)

def min1(s,a,h,d):
    def fg(x):
        m,r=normalize(x.reshape(s.shape))
        f,g,_=obj(m,a,h,d)
        return f,((g-(g*m).sum(axis=1,keepdims=True)*m)/r/len(m)).ravel()
    fit=minimize(fg,s.ravel(),jac=True,method='L-BFGS-B',
                 options=dict(maxiter=2000,ftol=2e-15,gtol=1e-10))
    m=normalize(fit.x.reshape(s.shape))[0]; e,g,sc=obj(m,a,h,d)
    gt=g-(g*m).sum(axis=1,keepdims=True)*m
    kk=np.abs(np.fft.fftfreq(len(m))); pw=np.abs(np.fft.fft(m,axis=0))**2
    tail=float(pw[kk>.35].sum()/pw.sum())
    return m, dict(tail=tail,n=len(m),energy=e, max_tangent=np.linalg.norm(gt,axis=1).max(),success=bool(fit.success),
                   iterations=fit.nit,pitch=abs(1/sc) if abs(sc)>1e-10 else None,mean_nz=m[:,2].mean())

def run(a,h):
    d=tensor('rashba')[:,0]; u=uniform(a,h); z=u['mean_nz']; y=np.sqrt(1-z*z)
    cycl=cycloid(a,h,np.linalg.norm(d)); cone=cone_x(a,h,d)
    n=65; p=TAU*np.arange(n)/n; out={}
    for kind in ('cycloid','tilt01','tilt08','tilt08reverse','random'):
        if kind=='cycloid': m=np.c_[np.sin(p),0*p,-np.cos(p)]
        else:
            amp=.1 if kind=='tilt01' else .8
            sign=-1 if kind=='tilt08reverse' else 1
            m=np.tile([0.,y,z],(n,1)) + amp*np.c_[np.cos(p), sign*z*np.sin(p),-sign*y*np.sin(p)]
            if kind=='random': m+=.5*np.random.default_rng(151004262).normal(size=m.shape)
        m=normalize(m)[0]; rows=[]
        for N in (65,129,257):
            m=normalize(resample(m,N,axis=0))[0]
            m,r=min1(m,a,h,d);rows.append(r)
        hi=rows[-1];lo=rows[-2]
        out[kind]={'accepted':bool(hi['success'] and hi['max_tangent']<3e-6 and hi['tail']<1e-8 and hi['pitch'] is not None and 4.01<hi['pitch']<100 and abs(hi['energy']-lo['energy'])<1e-6),'rows':rows}
    return dict(a=a,h=h,uniform=u,restricted_cycloid=cycl.energy,restricted_cone=cone['energy'],unrestricted_profiles=out)

if __name__=='__main__':
    path=Path(sys.argv[1])
    path.write_text(json.dumps([run(1.5,h) for h in [1.25,1.35,1.4,1.45,1.55]],indent=2,allow_nan=False))
