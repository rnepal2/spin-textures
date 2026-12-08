"""Independent reduction from sampled charge and core coordinates."""
import argparse, json
from pathlib import Path
import numpy as np
from scipy.stats import t, binomtest

def estimate(x):
    a=np.asarray(x)
    n=len(a)
    if n<2: raise ValueError('Need more than one independent seed')
    avg=a.mean(0)
    h=t.ppf(.975,n-1)*a.std(0,ddof=1)/np.sqrt(n)
    return np.stack((avg,avg-h,avg+h),axis=-1).tolist()

def summ(d):
    groups={}
    raw={(a['dt_ps'],a['seed'],a['period_rows'],a['sign']):a for a in d['rows']}
    assert len(raw)==len(d['rows'])
    for spacing in sorted({k[0] for k in raw},reverse=True):
        seeds=sorted({k[1] for k in raw if k[0]==spacing})
        for period in d['periods']:
            minus, uniform, plus=([raw[spacing,i,q,s] for i in seeds] for q,s in [(period,-1),(0,0),(period,1)])
            H=int(d['duration_ps'])
            window=H-2
            losses={}
            for sign,sub in zip(('reverse','uniform','forward'),(minus,uniform,plus)):
                count=0; sampled=[]
                for r in sub:
                    q=[v[0] for v in r['trace']]
                    assert len(q)==H+1 and q[0]==-1
                    onset=next((i for i in range(1,window+1) if all(abs(x)<.5 for x in q[i:i+3])),None)
                    assert (onset is not None)==r['observed']
                    assert r['time_ps']==(onset if onset is not None else window)
                    sampled.append(all(x==-1 for x in q));count+=int(r['observed'])
                    assert r['max_spin_norm_error']<1e-12
                losses[sign]=dict(n=len(seeds),count=count,all_samples_q_minus1=sum(sampled),
                                  ci95=list(binomtest(count,len(seeds)).proportion_ci()))
            # A trace is eligible at a particular time only if all three matches remain trackable there.
            arr=np.array([[r['trace'] for r in rr] for rr in zip(minus,uniform,plus)],dtype=float)[...,1:]
            odd=(arr[:,2]-arr[:,0])/2
            even=(arr[:,2]+arr[:,0])/2-arr[:,1]
            clean=[np.isfinite(arr[:,:,j]).all(axis=(1,2)) for j in range(H+1)]
            # The forward initial sign is local. Count observed core crossings
            # beyond the monotonic interval (one quarter wavelength either side).
            # Convert using the run's recorded initial slope, not a silent default.
            lam=2*np.pi*d['amp36_K']*(period/36)/d['slope_K_nm']
            crossed=(np.abs(arr[...,1])>lam/4).any(axis=2)
            groups[str(spacing),period]=dict(seeds=seeds,losses=losses,horizon=H,
                monotonic_halfwidth_nm=float(lam/4),outside_initial_slope_region=dict(zip(
                    ('reverse','uniform','forward'),crossed.sum(axis=0).astype(int).tolist())),
                complete=[int(m.sum()) for m in clean],time_ps=list(range(H+1)),
                odd=[estimate(odd[m,j]) for j,m in enumerate(clean)],
                even_minus_uniform=[estimate(even[m,j]) for j,m in enumerate(clean)],
                by_bath={b:[estimate(arr[m,i,j]) for j,m in enumerate(clean)] for i,b in enumerate(('reverse','uniform','forward'))},
                endpoints=dict(zip(map(str,seeds),odd[:,-1].tolist())),
                all_bath_endpoints=dict(zip(map(str,seeds),arr[:,:,-1].tolist())))
    return groups

def pkg(docs):
    g={str(d['size']):summ(d) for d in docs}
    A,Af,B,C=(g['36']['0.002',36],g['36']['0.001',36],g['72']['0.002',36],g['72']['0.002',72])
    def normdelta(a,b,mode='endpoints'):
        return np.asarray([np.array(b[mode][k])-a[mode][k] for k in sorted(a[mode].keys()&b[mode].keys())])
    return dict(groups={n:{f'{dt}/{p}':x for (dt,p),x in specs.items()} for n,specs in g.items()},
        central_slope_K_nm=docs[0]['slope_K_nm'], horizon_ps=docs[0]['duration_ps'],
        extent_72_minus_36_same_bath=estimate(normdelta(A,B)),
        profile_72_versus_36_on_72=estimate(normdelta(B,C)),
        dt_change_36_max_abs_bath_endpoint_nm=float(abs(normdelta(A,Af,'all_bath_endpoints')).max()),
        cohort_schema='Per component [mean, 95% pointwise Student-t lower, upper]; x then y. Reuse same uniform path within size/dt; same seed blocks across size does not imply sitewise matched noise.',
        based_on=['36.json','72.json'])

def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('data_dir',type=Path);p=a.parse_args().data_dir
    d=pkg([json.loads((p/f'{n}.json').read_text()) for n in (36,72)])
    (p/'gradient-comparison.json').write_text(json.dumps(d,separators=(',',':'),allow_nan=False)+'\n')
    for n, groups in d['groups'].items():
        for cond,g in groups.items():
            print(n,cond,'by bath', {key:np.round(v[-1],3).tolist() for key,v in g['by_bath'].items()},
                 'odd (16/32/40 ps)',np.round(np.array(g['odd'])[[16,32,40]],4),g['losses'])
    print({k:v for k,v in d.items() if k!='groups'})
if __name__=='__main__': main()
