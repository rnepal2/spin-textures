"""Stationary centered annihilation candidates in a periodic lattice with local K."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import eigsh, spsolve

from defect_gate import MAT, energy_gradient, experiment, neel_seed, normalize, patch, relax, readout
from src.atomistic import TriangularLattice


def force(L, s, B, dk):
    e,g=energy_gradient(L,s,B,dk)
    return e,g-(g*s).sum(axis=-1,keepdims=True)*s


def hessian(L, s, B, dk):
    m=s.reshape(-1,3)
    _,g=energy_gradient(L,s,B,dk)
    g=g.reshape(-1,3)
    p=normalize(np.cross(m,np.eye(3)[np.abs(m).argmin(axis=-1)]))
    u=np.stack((p,np.cross(m,p)),axis=-1)
    k=np.broadcast_to(MAT.anisotropy_mev+dk,s.shape[:2]).ravel()
    h=-(g*m).sum(axis=-1)[:,None,None]*np.eye(2)-2*k[:,None,None]*u[:,2,:,None]*u[:,2,None,:]
    rs,cs,ds=[],[],[]
    def add(i,j,b):
        rs.append(np.broadcast_to(2*i[:,None,None]+np.arange(2)[None,:,None],b.shape).ravel())
        cs.append(np.broadcast_to(2*j[:,None,None]+np.arange(2)[None,None,:],b.shape).ravel())
        ds.append(b.ravel())
    ids=np.arange(len(m))
    add(ids,ids,h)
    for i,j,d in L.bonds:
        h=-MAT.exchange_mev*np.eye(3)+MAT.dmi_mev*np.cross(d,np.eye(3)).T
        b=u[i].transpose(0,2,1)@h@u[j]
        add(i,j,b)
        add(j,i,b.transpose(0,2,1))
    H=coo_matrix((np.concatenate(ds),(np.concatenate(rs),np.concatenate(cs))),shape=(2*len(m),)*2).tocsc()
    return H,u,np.einsum('nia,ni->na',u,g).ravel()


def modes(L,s,B,dk):
    H,u,_=hessian(L,s,B,dk)
    w,v=eigsh(H,k=3,which='SA',tol=1e-9,v0=np.random.default_rng(78).normal(size=H.shape[0]))
    return w, np.einsum('nia,nak->nik',u,v.reshape(-1,2,3)).reshape(*s.shape,3)


def stationary(L,s,B,dk):
    I=eye(2*L.nx*L.ny,format='csc')
    for it in range(90):
        _,g=force(L,s,B,dk)
        if np.linalg.norm(g,axis=-1).max()<3e-7:
            return s,it
        norm=np.linalg.norm(g)
        H,u,b=hessian(L,s,B,dk)
        for shift in (0.,1e-5,1e-3,.03):
            bdir=spsolve(H+shift*I,-b)
            v=np.einsum('nia,na->ni',u,bdir.reshape(-1,2)).reshape(s.shape)
            amax=np.linalg.norm(v,axis=-1).max()
            if not np.isfinite(amax): continue
            v*=min(1.,.15/max(amax,1e-14))
            for j in range(12):
                candidate=normalize(s+v*2.**-j)
                if np.linalg.norm(force(L,candidate,B,dk)[1]) < norm:
                    s=candidate
                    break
            else:
                continue
            break
        else:
            raise RuntimeError(f'tangent Newton stalled: {norm}')
    raise RuntimeError('tangent Newton did not converge')


def validate(L,s,B,dk,start,center):
    es,gs=force(L,s,B,dk)
    wr,v=modes(L,s,B,dk)
    em,gm=force(L,start,B,dk)
    wm,_=modes(L,start,B,dk)
    vr=v[...,0]
    ep=.003
    er=[force(L,normalize(s+a*ep*vr),B,dk)[0] for a in (-1,1)]
    check=(sum(er)-2*es)/ep**2
    row=dict(status='unresolved',energy_meV=es,min_energy_meV=em,residual_meV=float(np.linalg.norm(gs,axis=-1).max()),
             min_residual_meV=float(np.linalg.norm(gm,axis=-1).max()),Q=L.charge(s),lowest_eigenvalues_meV=wr.tolist(),
             min_eigenvalues_meV=wm.tolist(),FD_negative_curvature_meV=float(check))
    assert abs(check-wr[0])<1e-4
    if not (wr[0]<-.01 and wr[1]>1e-4 and wm[0] > (-1e-5 if not np.any(dk) else 1e-4) and es>em):
        return row
    ends=[]
    for sign in (-1,1):
        initial=normalize(s+sign*.09*vr)
        assert force(L,initial,B,dk)[0]<es
        a,e,f,it=relax(L,initial,B,dk)
        ends.append(readout(L,a,e,f,it,B,center))
    row['downhill']=ends
    ordered=sorted(ends,key=lambda q:q['Q'])
    if (ordered[0]['result']=='retained' and abs(ordered[0]['E_meV']-em)<5e-4
           and ordered[1]['result']=='uniform' and row['residual_meV']<3e-7 and row['min_residual_meV']<7e-6):
        row.update(status='validated_centered_index_one',barrier_meV=es-em)
    return row


def crop_seed(source, n):
    base=Path(source)
    meta=json.loads(base.with_suffix('.json').read_text())
    assert meta['route']=='strip_bulk' and meta['B_T']==4
    initial=np.load(base.with_suffix('.npz'))['spins'][meta['image_climbing']]
    # The strip candidate is centered on the positively oriented elementary
    # triangle {i0,j0}, {i0+1,j0}, {i0,j0+1}. Audit the recorded geometry.
    low=np.argwhere(initial[...,2]<0)
    assert len(low)==3
    j0,i0=low.min(axis=0)
    assert {tuple(x) for x in low}=={(j0,i0),(j0,i0+1),(j0+1,i0)}
    out=np.zeros((n,n,3))
    out[...,2]=1.
    sy,sx=initial.shape[:2]
    for jj in range(n):
        y=jj-n//2+j0
        if 0<=y<sy:
            for ii in range(n):
                x=ii-n//2+i0
                if 0<=x<sx:
                    # Smooth away the edge-canted open-strip background.
                    d=min(y,sy-1-y,x,sx-1-x,ii,n-1-ii,jj,n-1-jj)
                    f=min(1.,d/3.)
                    out[jj,ii]=normalize(f*initial[y,x]+(1-f)*out[jj,ii])
    return out,hashlib.sha256(base.with_suffix('.npz').read_bytes()).hexdigest()


def run(source,sizes,amps):
    design=dict(sigma_nm=.85,field_T=4,periodic=True,cases=[])
    for n in sizes:
        L=TriangularLattice(n,n,True)
        center=(n//2+1/3,n//2+1/3)
        sk=neel_seed(n,center)
        saddle,sha=crop_seed(source,n)
        design['seed_npz_sha256']=sha
        for amp in amps:
            dk=patch(n,center,amp,design['sigma_nm'])
            sk,e,f,_=relax(L,sk,4.,dk)
            assert abs(L.charge(sk)+1)<1e-6 and f<7e-6
            try:
                saddle,it=stationary(L,saddle,4.,dk)
                r=validate(L,saddle,4.,dk,sk,center)
                r.update(size=n,amplitude_meV=amp,newton_iterations=it)
            except (ValueError, RuntimeError, AssertionError) as err:
                r=dict(size=n,amplitude_meV=amp,status='unresolved',reason=str(err))
            design['cases'].append(r)
            print(n,amp,r.get('barrier_meV'),r['status'],flush=True)
    return design


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('source_4T_strip_bulk',type=Path)
    cli.add_argument('output',type=Path)
    cli.add_argument('--sizes',nargs='+',type=int,default=[48,64])
    cli.add_argument('--amps',nargs='+',type=float,default=[0.,-.125,-.25,-.375])
    a=cli.parse_args()
    result=run(a.source_4T_strip_bulk,a.sizes,a.amps)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
