"""Joint outcome contours from observed trajectories; no equilibrium-phase inference."""
import csv
from collections import Counter,defaultdict
from pathlib import Path
import json
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize
from scipy.special import logsumexp,softmax
from scipy.spatial import Delaunay
from matplotlib import pyplot as plt, rcParams
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

R=Path(__file__).resolve().parent
CLASSES=('skyrmion','interior','edge','unresolved')
WIDTH=183/25.4

def aggregate(rows,t):
    d=defaultdict(Counter)
    for (T,w,b,s),o in rows.items():
        if T==t:d[w,b][o]+=1
    xy=sorted(d)
    return np.array(xy),np.array([[d[q][o] for o in CLASSES] for q in xy])

def features(xy,degree):
    w=(xy[:,0]-.6)/.6
    h=(xy[:,1]-6)/2
    return np.array(([np.ones_like(w),w,h]+([w*w,h*h,w*h] if degree==2 else []))).T

def fit(xy,counts,degree,anchors=False):
    X=features(xy,degree); n=counts.sum(axis=1)
    # Relative logits vs the retained state. Common weak ridge; stronger
    # regularization on curved terms to discourage unsupported islands.
    ridge=np.array([.15,.50,.50]+([2.5]*3 if degree==2 else []))[:,None]
    def calc(v):
        Z=v.reshape(-1,3)
        a=np.column_stack((np.zeros(len(X)),X@Z))
        return n@logsumexp(a,axis=1)-np.sum(counts*a)+.5*np.sum(ridge*Z*Z),(
            X.T@((n[:,None]*softmax(a,axis=1)-counts)[:,1:])+ridge*Z).ravel()
    res=minimize(calc,np.zeros(X.shape[1]*3),jac=True,method='L-BFGS-B',
        options={'ftol':1e-12,'gtol':1e-7,'maxiter':500})
    assert res.success,res.message
    beta=res.x
    if anchors:
        lo,_=wilson(counts,n[:,None])
        eligible_edge=np.sum(counts[:,2]/n>.5)>=2 and np.any(lo[:,2]>.5)
        i,j=np.where((lo>.5)&(np.arange(4)<(3 if eligible_edge else 2)))
        if len(i):
            a=X[i]; one=np.eye(4)[j,1:]
            def probs(v):
                return softmax(np.column_stack((np.zeros(len(a)),a@v.reshape(-1,3))),axis=1)
            def cons(v):
                pr=probs(v)
                return pr[np.arange(len(a)),j]-.5001
            def jac(v):
                p=probs(v)
                factor=(one-p[:,1:])*p[np.arange(len(a)),j,None]
                return (a[:,:,None]*factor[:,None,:]).reshape(len(a),-1)
            r=minimize(calc,beta,jac=True,method='SLSQP',
                       constraints=[dict(type='ineq',fun=cons,jac=jac)],
                       options=dict(ftol=1e-9,maxiter=300))
            if r.success and np.min(cons(r.x))>=-1e-7:
                return r.x.reshape(-1,3),len(i),True
        return beta.reshape(-1,3),len(i),False
    return beta.reshape(-1,3)

def predict(xy,coef):
    return softmax(np.column_stack((np.zeros(len(xy)),features(xy,1 if len(coef)==3 else 2)@coef)),axis=1)

def brier(counts,p):
    return float((np.sum(counts,axis=1)@(1+np.sum(p*p,axis=1))-2*np.sum(counts*p))/np.sum(counts))

def cross_score(x,c,degree):
    pred=np.empty_like(c,dtype=float)
    for b in np.unique(x[:,1]):
        k=x[:,1]==b
        pred[k]=predict(x[k],fit(x[~k],c[~k],degree))
    return brier(c,pred)

def wilson(k,n):
    ph=k/n
    z=1.959963984540054
    center=(ph+z*z/(2*n))/(1+z*z/n)
    margin=z*np.sqrt(ph*(1-ph)/n+z*z/(4*n*n))/(1+z*z/n)
    return np.maximum(0.,center-margin),np.minimum(1.,center+margin)
