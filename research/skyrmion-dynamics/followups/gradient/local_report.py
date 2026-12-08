"""Audit exact replay and sensitivity to the position estimator."""
import argparse
import json
from pathlib import Path
import numpy as np
from analyze import estimate

def reduce(path):
    ref=json.loads((path/'72.json').read_text())
    primary={(r['seed'],r['period_rows'],r['sign']):r for r in ref['rows']}
    audit={(r['seed'],r['period'],r['sign']):r for r in json.loads((path/'local-audit.json').read_text())}
    seeds=sorted({k[0] for k in audit})
    rows={}
    residual=[]
    for per in (36,72):
        by_tracker={}
        for tracker in ('whole_box','negative_core'):
            bysign=[]
            for sign in (-1,1):
                cases=[]
                for seed in seeds:
                    k=seed,per,sign
                    r=audit[k]
                    assert r['initial_sha256']==ref['model']['initial']['initial_sha256']
                    assert r['engine_sha256']==ref['model']['engine']['sha256']
                    assert all(z[0]==-1 for z in primary[k]['trace'])
                    xy=np.array(r[f'{tracker}_xy_nm'])
                    assert xy.shape==(41,2)
                    if tracker=='whole_box':
                        residual.append(float(abs(xy-np.array(primary[k]['trace'])[:,1:]).max()))
                    cases.append(xy)
                bysign.append(np.array(cases))
            by_tracker[tracker]=(bysign[1]-bysign[0])/2
        rows[per]=by_tracker
    assert max(residual)<5.01e-7
    def summarize(a):
        return dict(estimates=[estimate(a[:,j]) for j in range(41)], per_seed_endpoint=a[:,-1].tolist())
    profile={k:summarize(rows[72][k]-rows[36][k]) for k in rows[36]}
    metric_dif={per:summarize(v['whole_box']-v['negative_core']) for per,v in rows.items()}
    d=dict(seeds=seeds,
           by_profile={per:{k:summarize(a) for k,a in r.items()} for per,r in rows.items()},
           profile_contrasts=profile,whole_box_minus_negative_core=metric_dif,
           exact_primary_replay_max_abs_coordinate_rounding_nm=max(residual),
           sampling_times_ps=list(range(41)),
           interpretation_scope="Positions recalculated from negative m_z only, fixed deterministic replay of five seeds from primary cohort; not independent physical simulations. Intervals pointwise.")
    (path/'local-audit-comparison.json').write_text(json.dumps(d,separators=(',',':'),allow_nan=False)+'\n')
    for per,v in d['by_profile'].items():
        print(per, {k:np.rint(np.array(a['estimates'])[[1,16,40]]*1000).astype(int).tolist() for k,a in v.items()})
    print('long minus short model response', {k:np.round(a['estimates'][-1],4).tolist() for k,a in profile.items()})
    print('matched primary residual',max(residual))
    return d

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data_dir',type=Path)
    reduce(p.parse_args().data_dir)
