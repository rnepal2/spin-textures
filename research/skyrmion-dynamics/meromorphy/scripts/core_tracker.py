"""Independent charge-density tracker and local spacetime balance audit."""
import numpy as np
from scipy.ndimage import gaussian_filter, maximum_filter
from flight2_core_audit import Prisms,tri,A,wrap

class Tube(Prisms):
    def __init__(self,L,sigma):
        super().__init__(L)
        self.last=None; self.gap=0; self.ended=False; self.sigma=sigma
        self.shape=(L.ny,L.nx)

    def fields(self,a):
        q=tri(*a[self.L.triangles].transpose(1,0,2))
        loc=np.bincount(self.L.triangles.ravel(),np.repeat(q/3,3),minlength=len(a))
        m=gaussian_filter(a[:,2].reshape(self.shape),self.sigma,mode=('nearest','wrap')).ravel()
        ch=gaussian_filter(-loc.reshape(self.shape),self.sigma,mode=('constant','wrap')).ravel()
        return q,m,ch

    def track(self,spins,dt):
        qs=[]; rows=[]
        for u in spins:
            a=u.reshape(-1,3); q,m,ch=self.fields(a); qs.append(q)
            d=self.detect(q,m,ch,a,dt)
            if not rows and not (-1.12<q.sum()<-.85 and d and d['q'][0]<-.65):
                return None,None
            rows.append(d)
        return np.array(qs),rows

    def detect(self,q,m,ch,a,dt):
        if self.ended:return None
        # Independent inputs: a localized down-spin depression and a negative
        # solid-angle blob. Use a bounded prediction gate, not the largest cluster.
        score=ch*(1+np.clip(.35-m,0,1.2))
        if self.last:
            d=self.dist(self.i,self.j,self.last)
            gate=.45+.65*dt+min(self.gap*dt,.7)*.35
            score*=np.exp(-.25*(d/gate)**2)
            score[d>gate]=0
        peaks=maximum_filter(score.reshape(self.shape),3,mode=('nearest','wrap')).ravel()
        ix=np.flatnonzero((score>=peaks)&(ch>.004)&(m<.50))
        candidates=[]
        for j in ix[np.argsort(score[ix])[::-1][:9]]:
            c=(int(self.i[j]),int(self.j[j]))
            r=self.dist(self.ti,self.tj,c)
            v=[float(q[r<radius].sum()) for radius in (1.25,1.65,2.05)]
            if v[0]>-.34 or v[1]>-.37:continue
            if v[2]>-.32:continue
            dep=float(min(c[1],self.L.ny-1-c[1])*A*np.sqrt(3)/2)
            candidates.append((float(score[j]),c,v,dep))
        ambiguous=False
        if len(candidates)>1:
            a0,c0,_,_=candidates[0]
            m0=self.dist(self.ti,self.tj,c0)<1.20
            negative=np.maximum(-q,0.)
            for a1,c1,_,_ in candidates[1:]:
                if a1<.90*a0 or self.dist(*c1,c0)<=.60:continue
                m1=self.dist(self.ti,self.tj,c1)<1.20
                same_blob=negative[m0&m1].sum()/max(1e-9,min(negative[m0].sum(),negative[m1].sum()))
                if same_blob<.57:ambiguous=True
        if not candidates or ambiguous:
            self.gap+=1
            if self.gap*dt>.81:self.ended=True
            return None
        _,c,v,dep=candidates[0]
        self.gap=0;self.last=c
        d=self.dist(self.i,self.j,c)
        w=np.maximum(-a[:,2],0.)**2
        # Spatially localized contact, not a lone thermally reversed wall site.
        contact=bool(dep<.95 and np.count_nonzero((d<.95)&(w>.10)&
                      ((self.j==0)|(self.j==self.L.ny-1)))>=2)
        return dict(c=c,q=v,dep=dep,contact=contact)

    def flux_matrices(self,x):
        f0=[];f1=[]
        for u,v in zip(x[:-1],x[1:]):
            a,b=u.reshape(-1,3),v.reshape(-1,3)
            p,q=a[self.edges].transpose(1,0,2)
            pp,qp=b[self.edges].transpose(1,0,2)
            f0.append(tri(p,q,qp)+tri(p,qp,pp))
            f1.append(tri(p,q,pp)+tri(q,qp,pp))
        f=np.array([f0,f1]);return f,np.concatenate((np.zeros_like(f[:,:1]),np.cumsum(f,axis=1)),axis=1)

    def disk(self,c,radius,q,f,prefix):
        mask=self.dist(self.ti,self.tj,c)<radius
        fringe=np.bincount(self.idx[mask].ravel(),self.sgn[mask].ravel(),minlength=len(self.edges))
        edge=np.logical_and(fringe!=0,self.fringe!=0)
        assert np.array_equal(fringe[edge],self.fringe[edge])
        qdisk=q[:,mask].sum(axis=1)
        flux=prefix[:,:,edge]@fringe[edge]
        artificial=(fringe!=0)&~edge
        inside=prefix[:,:,artificial]@fringe[artificial]
        total=qdisk[None,:]-qdisk[0]+flux+inside
        if np.max(np.abs(total-np.rint(total)))>1e-7:
            raise ValueError('Nonintegral local spacetime balance')
        return dict(q=qdisk,physical=flux,artificial=inside,degree=np.rint(total).astype(int),mask=mask)

    def moving_balance(self,q,f,rows,radius):
        """Exact spacetime control-volume balance with a moving aperture.

        Swept charge Q_(i+1)(M_i)-Q_(i+1)(M_(i+1)) belongs to the
        artificial boundary, never to the physical outer wall.
        """
        centers=[]
        for d in rows:
            centers.append(d['c'] if d is not None else centers[-1])
        masks={}
        edges={}
        for c in set(centers):
            mask=self.dist(self.ti,self.tj,c)<radius
            fringe=np.bincount(self.idx[mask].ravel(),self.sgn[mask].ravel(),minlength=len(self.edges))
            a=np.flatnonzero((fringe!=0)&(self.fringe!=0))
            b=np.flatnonzero((fringe!=0)&(self.fringe==0))
            masks[c]=mask
            edges[c]=(a,b,fringe[a],fringe[b])
        qs=np.array([qi[masks[c]].sum() for qi,c in zip(q,centers)])
        physical=np.zeros((2,len(q)));artificial=np.zeros_like(physical)
        for i,(c,d) in enumerate(zip(centers[:-1],centers[1:])):
            a,b,g,h=edges[c]
            physical[:,i+1]=f[:,i,a]@g
            artificial[:,i+1]=(f[:,i,b]@h)+q[i+1,masks[c]].sum()-qs[i+1]
        degree=np.column_stack((np.zeros(2),np.diff(qs)[None,:]+physical[:,1:]+artificial[:,1:]))
        assert np.max(np.abs(degree-np.rint(degree)))<1e-7
        return qs,physical.cumsum(axis=1),artificial.cumsum(axis=1),np.rint(degree).astype(int)

    def moving_escape(self,q,f,rows,k,dt):
        if not any(d and d['contact'] for d in rows):return None
        if not any(d and d['dep']<1.50 for d in rows[max(0,k-round(7/dt)):]):return None
        banks=[self.moving_balance(q,f,rows,rad) for rad in (2.55,3.05)]
        tail=round(1.8/dt)
        for dly in (.8,1.6,2.8,4.8,7.0,10.0,14.,19.,24.,30.,38.,49.,60.):
            end=k+round(dly/dt)
            if end+tail>=len(q):continue
            sl=slice(end,end+tail+1)
            if any(np.quantile(np.abs(bs[0][sl]),.8)>.34 for bs in banks):continue
            for lb in (1.2,2,3.2,4.8,6,8,10,14,18,23):
                i=k-round(lb/dt)
                if i<0 or not rows[i] or rows[i]['q'][1]>-.72:continue
                if not any(d and d['contact'] for d in rows[i:end+1]):continue
                evidence=[]
                for charge,p,g,n in banks:
                    if not -1.28<charge[i]<-.72:break
                    ps=p[:,sl]-p[:,i,None]
                    gs=g[:,sl]-g[:,i,None]
                    # No branch event in either triangulation within the
                    # moving aperture from the last good approach.
                    if np.any(n[:,i+1:end+tail+1]!=0):break
                    if np.quantile(ps,.8)>-.68 or np.quantile(ps,.15)<-1.32:break
                    if np.quantile(abs(gs),.85)>.27 or np.max(abs(ps[0]-ps[1]))>.14:break
                    evidence.append(dict(physical=np.median(ps,axis=1).tolist(),
                       artificial=np.median(gs,axis=1).tolist(),start_q=float(charge[i]),
                       end_q=float(np.median(charge[sl]))))
                if len(evidence)==2:
                    return dict(label='edge',reason='moving_spacetime_balance',bracket_ps=[i*dt,end*dt],
                        last_core_ps=k*dt,center=rows[k]['c'],local=evidence)
        return None

    def evaluate(self,x,dt):
        q,rows=self.track(x,dt)
        if rows is None:return dict(label=None,reason='no_initial_core')
        strong=lambda d:d is not None and d['q'][0]<-.55 and d['q'][1]<-.62
        idx=[i for i,d in enumerate(rows) if strong(d)]
        if not idx:return dict(label=None,reason='no_strong_track')
        f,prefix=self.flux_matrices(x)
        quiet=round(1.6/dt)
        end=rows[-(round(3.2/dt)+1):]
        # Survival requires unbroken identity plus terminal winding. Inspect
        # local prism sources through every tracked step, not whole-strip Q.
        if (sum(strong(y) for y in end)>=.85*len(end) and
            sum(y is not None for y in rows)>=.85*len(rows)):
            bad=0
            for i in range(1,len(rows)):
                d=rows[i-1]
                if d is None: continue
                mask=self.dist(self.ti,self.tj,d['c'])<1.15
                n=q[i,mask]-q[i-1,mask]+(f[:,i-1,self.idx[mask]]*self.sgn[mask]).sum(axis=-1)
                if np.any(np.abs(n)>=.5-1e-8):bad+=1
            if not bad:
                return dict(label='skyrmion',reason='track_and_late_charge',end_q=float(np.median([d['q'][1] for d in end if d])),
                            track_before_ps=float(idx[-1]*dt),site_path=[r['c'] if r else None for r in rows[::max(1,round(.8/dt))]])
        # Only audit the final tracked loss, refusing repeated relabelling.
        k=idx[-1]
        if k+quiet+2>=len(rows):return dict(label=None,reason='not_enough_recovery')
        ref=rows[k]
        if any(strong(x) for x in rows[k+1:k+quiet+1]):raise AssertionError('bad endpoint')
        for delay in (.4,.8,1.2,1.8,2.6,3.6):
            stop=k+round(delay/dt)
            if stop+quiet>=len(rows):continue
            # Same fixed volume before and after. Inside flux is the flux
            # across the *artificial* part, i.e. motion out of our aperture.
            for startdelay in (.0,.6,1.2,2.2):
                i=k-round(startdelay/dt)
                if i<0 or not strong(rows[i]):continue
                st=rows[i]
                if self.dist(*ref['c'],st['c'])>.66:continue
                c=ref['c']
                rs=(1.65,2.10) if ref['dep']<1.8 else (1.35,1.75)
                measured=[]
                for radius in rs:
                    d=self.disk(c,radius,q,f,prefix)
                    sl=slice(stop,stop+quiet+1)
                    drop=d['q'][sl]
                    p=d['physical'][:,sl]-d['physical'][:,i,None]
                    g=d['artificial'][:,sl]-d['artificial'][:,i,None]
                    n=d['degree'][:,sl]-d['degree'][:,i,None]
                    if not -.1-1.16<d['q'][i]<-.60 or np.quantile(abs(drop),.8)>.32:
                        break
                    if np.quantile(abs(g),.85)>.24:break
                    measured.append((p,g,n,float(d['q'][i]),float(np.median(drop))))
                if len(measured)<2:continue
                edge_contact=any(x and x['contact'] for x in rows[max(0,i-round(2/dt)):k+1])
                if edge_contact and ref['dep']<1.25 and all((abs(n).max()==0 and
                      np.quantile(p,.8)<-.61 and np.quantile(p,.15)>-1.38 and
                      np.max(abs(p[0]-p[1]))<.13) for p,g,n,_,_ in measured):
                    label='edge'
                elif ref['dep']>1.65 and not any(r and r['contact'] for r in rows[:k+1]) and all(
                      np.all(n==1) and np.max(abs(p))<.18 for p,g,n,_,_ in measured):
                    label='interior'
                else:continue
                return dict(label=label,reason='local_charge_flux_source_closure',bracket_ps=[i*dt,stop*dt],last_core_ps=k*dt,
                        min_distance_nm=ref['dep'],center=c,local=[dict(physical=np.median(p,axis=1).tolist(),
                        artificial=np.median(g,axis=1).tolist(),degree=n[:,0].tolist(),start_q=u,end_q=v) for p,g,n,u,v in measured])
        escape=self.moving_escape(q,f,rows,k,dt)
        if escape:return escape
        return dict(label=None,reason='no_unique_physical_witness',last_core_ps=k*dt,distance_nm=ref['dep'],
                    any_contact=any(r and r['contact'] for r in rows),end_global_q=float(q[-1].sum()))

def assess(x,L,cadence):
    aa=Tube(L,1.45).evaluate(x,cadence)
    bb=Tube(L,1.85).evaluate(x,cadence)
    label=aa['label'] if aa['label'] and aa['label']==bb['label'] else None
    if label in ('edge','interior'):
        if abs(aa['bracket_ps'][1]-bb['bracket_ps'][1])>1.6:label=None
    return dict(outcome=label,first=aa,second=bb)
