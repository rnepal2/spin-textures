"""Localize charge-balance jumps on space–time prisms and track connected cores."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from src.atomistic import Material, TriangularLattice

# Reference nearest-neighbor spacing, nm.
A = Material().spacing_nm


def tri(a,b,c):
    a,b,c = [np.asarray(x,dtype=np.float64) for x in (a,b,c)]
    return np.arctan2(np.sum(a*np.cross(b,c),axis=-1),
                      1+np.sum(a*b+b*c+c*a,axis=-1))/(2*np.pi)


def wrap(x,n,on):
    return (x+n/2)%n-n/2 if on else x


class Prisms:
    def __init__(self, L):
        self.L=L
        t = L.triangles
        segment=np.stack((t,np.roll(t,-1,axis=-1)),axis=-1)
        edge=np.sort(segment,axis=-1)
        self.edges, self.idx = np.unique(edge.reshape(-1,2),axis=0,return_inverse=True)
        self.idx=self.idx.reshape(-1,3)
        self.sgn=np.where(segment[:,:,0]<segment[:,:,1],1,-1)
        self.fringe=np.bincount(self.idx.ravel(),self.sgn.ravel(),minlength=len(self.edges))
        j,i = np.indices((L.ny,L.nx))
        self.i,self.j=i.ravel(),j.ravel()
        ti,tj=self.i[t],self.j[t]
        self.ti=ti[:,0]+wrap(ti-ti[:,[0]],L.nx,L.periodic[0]).mean(axis=1)
        self.tj=tj[:,0]+wrap(tj-tj[:,[0]],L.ny,L.periodic[1]).mean(axis=1)
        self.edge_depth= np.minimum(self.tj,L.ny-1-self.tj)
        self.end1,self.end2=self.edges.T

    def dist(self, i, j, center):
        ci,cj=center
        x=wrap(i-ci,self.L.nx,self.L.periodic[0])
        y=wrap(j-cj,self.L.ny,self.L.periodic[1])
        # For reported local radii, within a half-box; nearby images dominate.
        return A*np.hypot(x+y/2,y*np.sqrt(3)/2)

    def flux(self,a,b,flip=False):
        p,q=a[self.edges].transpose(1,0,2)
        pp,qp=b[self.edges].transpose(1,0,2)
        if flip:
            return tri(p,q,pp)+tri(q,qp,pp)
        return tri(p,q,qp)+tri(p,qp,pp)

    def dominant(self,a):
        """Component finding is independent of the winding statistic."""
        down=np.flatnonzero(a[:,2] < 0)
        if not len(down): return None
        index=np.full(len(a),-1,dtype=int); index[down]=np.arange(len(down))
        x,y=index[self.end1],index[self.end2]
        keep=(x>=0)&(y>=0)
        adj=coo_matrix((np.ones(keep.sum(),dtype=np.int8),(x[keep],y[keep])),shape=(len(down),)*2).tocsr()
        _, labels=connected_components(adj,directed=False)
        counts=np.bincount(labels)
        winner=np.argsort(counts)[::-1]
        ids=down[labels==winner[0]]
        w=np.maximum(-a[ids,2],0)**2
        def center(v,n,on):
            v=v[ids]
            if not on:return float(v@w/w.sum())
            return float(np.angle(np.exp(v*2j*np.pi/n)@w)*n/(2*np.pi)%n)
        return dict(center=(center(self.i,self.L.nx,self.L.periodic[0]),
                            center(self.j,self.L.ny,self.L.periodic[1])),
                    sites=int(len(ids)), second_sites=int(counts[winner[1]]) if len(winner)>1 else 0,
                    min_mz=float(a[ids,2].min()),
                    edge_touch=bool(np.any((self.j[ids]==0)|(self.j[ids]==self.L.ny-1))) and not self.L.periodic[1])

    def run(self,spins,times,radii=(1.,1.5,2.)):
        res=[]; total_flux=0.; alt_flux=0.; initial_core=None
        prev=old_q=old_core=None
        max_closure_err=0.
        for t, a in zip(times,spins):
            a=a.reshape(-1,3)
            a=(a/np.linalg.norm(a.astype(float),axis=-1)[:,None]).astype(float)
            q=tri(*a[self.L.triangles].transpose(1,0,2))
            c=self.dominant(a)
            if not res:
                initial_core=c["center"] if c else ((self.L.nx-1)/2,(self.L.ny-1)/2)
            if c:
                d=self.dist(self.ti,self.tj,c["center"])
                c["Q_local"]=[float(q[d<r].sum()) for r in radii]
                c["center_to_edge_nm"]=None if self.L.periodic[1] else float(min(c["center"][1], self.L.ny-1-c["center"][1])*A*np.sqrt(3)/2)
            fixed_d=self.dist(self.ti,self.tj,initial_core)
            row=dict(t_ps=float(t),Q=float(q.sum()),core=c,
                     Q_initial_disk=[float(q[fixed_d<r].sum()) for r in radii])
            if not self.L.periodic[1]:
                row["Q_edge_2_rows"]=float(q[self.edge_depth<2].sum())
            if prev is not None:
                counts=[]; events=[]
                for flip in (False,True):
                    f=self.flux(prev,a,flip)
                    delta=q-old_q+(f[self.idx]*self.sgn).sum(axis=1)
                    n=np.rint(delta).astype(int)
                    err=float(np.max(np.abs(n-delta)))
                    max_closure_err=max(max_closure_err,err)
                    if err>1e-8:
                        raise ValueError(f"Prism is not integer-closed: {err:g}")
                    mask=n!=0
                    if old_core:
                        near=self.dist(self.ti[mask],self.tj[mask],old_core["center"]) < 1.5
                    else:
                        near=np.zeros(np.count_nonzero(mask),dtype=bool)
                    edge=(self.edge_depth[mask]<2) & (not self.L.periodic[1])
                    labels=[int(np.count_nonzero(mask)),int(n[mask].sum()),int(np.sum(edge)),
                            int(n[mask][edge].sum()),int(np.sum(near)),int(n[mask][near].sum())]
                    counts.append(labels)
                    events.append([[float(self.ti[k]%self.L.nx if self.L.periodic[0] else self.ti[k]),
                                    float(self.tj[k]%self.L.ny if self.L.periodic[1] else self.tj[k]),
                                    None if self.L.periodic[1] else float(self.edge_depth[k]*A*np.sqrt(3)/2),
                                    int(n[k])] for k in np.flatnonzero(mask)])
                    # Main diagonal varies by canonical site IDs; alternate is cadence sensitivity.
                    val=float(f@self.fringe)
                    if abs(float((q-old_q).sum())+val-int(n.sum()))>1e-8:
                        raise ValueError("Local prism sum fails global boundary closure")
                    if flip: alt_flux+=val
                    else: total_flux+=val
                row.update(flux=total_flux,alt_flux=alt_flux,prisms=counts[0],alt_prisms=counts[1], events=events[0], alt_events=events[1])
            else:
                row.update(flux=0.,alt_flux=0.,prisms=[0]*6,alt_prisms=[0]*6, events=[], alt_events=[])
            row["balance"]=row["Q"]-res[0]["Q"]+total_flux if res else 0.
            res.append(row)
            prev,old_q,old_core=a,q,c
        return dict(radii_nm=radii, prism_columns=["count","signed_sum","edge_2_rows_count","edge_2_rows_signed_sum","prev_dominant_1p5nm_count","prev_dominant_1p5nm_signed_sum"],
                    event_columns=["primitive_i","primitive_j","distance_to_edge_nm","degree"],
                    max_prism_integer_error=max_closure_err,trace=res)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path); p.add_argument("paths",nargs="+",type=Path)
    p.add_argument("--stride",type=int,default=1); a=p.parse_args()
    a.out.mkdir(exist_ok=True,parents=True)
    for path in a.paths:
        nx=48
        if path.stem.startswith("periodic-hot-FM-"):
            ny, per=48,1
        elif path.stem.startswith("null-"):
            bits=path.stem.split('-')
            ny, per=48,int(bits[1])
        else:
            bits=path.stem.split('-')
            ny, per=int(bits[1]),int(bits[2])
        with np.load(path) as arr:
            spins=arr["spins"][::a.stride]; times=arr["time_ps"][::a.stride]
        nx=spins.shape[2]
        if ny != spins.shape[1]: raise ValueError(f"Unexpected geometry: {path}")
        lat=TriangularLattice(nx,ny,(True,bool(per)))
        out=Prisms(lat).run(spins,times)
        out.update(npz=path.name,nx=nx,ny=ny,wrap_y=bool(per),sha256=__import__("hashlib").sha256(path.read_bytes()).hexdigest())
        (a.out/(path.stem+f'-audit-{a.stride}.json')).write_text(json.dumps(out,separators=(',',':'))+'\n')

if __name__=='__main__': main()
