"""Summarize measured candidates and resolve sign changes without filling untested regions."""
import argparse,json
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
FAMILIES=('spiral','triangular','square','uniform')

def summarize(row):
    by={k:[] for k in FAMILIES+('other',)}
    by['uniform']=[row['uniform']]
    for c in row['one']+row['two']:
        if c['accepted']: by[c['family']].append(c)
    vals={k:min(p['f'] for p in cs) for k,cs in by.items() if cs}
    fam=min(vals,key=vals.get)
    f=vals[fam]
    # A uniform tilted branch cannot be locally stable under this condition.
    unstable=(fam=='uniform' and 0<row['a']<2 and row['h']<2*row['a'])
    # An unresolved lower energy witness on the independent quadrature excludes a clear label.
    invalid=[c for c in row['one']+row['two'] if not c['accepted'] and c['f']<f-2e-5 and (c.get('quad_delta',0)<2e-6)]
    # Equal-energy orientations may enter the 'other' diagnostic bucket due to
    # low contrast, harmonics or reporting; leave those points unlabeled.
    near=sorted(vals.values())
    runner_margin=near[1]-near[0] if len(near)>1 else None
    raw=fam
    guaranteed=row['a']>=2 or row['h']>=max(2,2*row['a']+1)
    if guaranteed:
        if f<row['uniform']['f']-2e-7:
            raise ValueError(f"Candidate below proven bound at {(row['a'],row['h'])}")
        fam='uniform'
    elif raw=='other' or unstable or invalid or (runner_margin is not None and runner_margin<3e-6):
        fam='unresolved'
    return dict(a=row['a'],h=row['h'],family=fam,lowest=raw,f=f,energies=vals,margin=runner_margin,unqualified_lower=len(invalid))

def load():
    files=sorted((HERE/'run').glob('*.json'),key=lambda p:p.name.endswith('.fine.json'))
    rows={}
    for f in files:
        r=json.loads(f.read_text())
        r['profile_only']=f.name.endswith('.profile.json')
        key=(r['a'],r['h'])
        if key not in rows:
            rows[key]=r
        else:
            # Keep independently qualified witnesses; a refinement may leave
            # a basin found by a lower-resolution seed.
            rows[key]['profile_only'] &= r['profile_only']
            rows[key]['one']+=r['one']
            rows[key]['two']+=r['two']
    # Archived source records make the reviewed points repeatable without
    # repeating every long continuation. Local checks replace the same files.
    checkpoints={f.name:f for f in (HERE/'results/continuation').glob('*.jsonl')}
    checkpoints.update({f.name:f for f in (HERE/'continuation').glob('*.jsonl')})
    for f in sorted(checkpoints.values()):
        for line in f.read_text().splitlines():
            v=json.loads(line); key=(v['a'],v['h'])
            if key in rows: rows[key]['two'].append(v)
    return {key:summarize(row) for key,row in rows.items()
            if not row['profile_only']
            or {'SC','SkX'} <= {x['seed'] for x in row['two']}}

def segments(pts):
    by=defaultdict(list)
    for (a,h),p in sorted(pts.items()): by[a].append(p)
    brackets=[]; refine=[]
    for rs in by.values():
        for l,r in zip(rs,rs[1:]):
            p,q=l['family'],r['family']
            if p==q or 'unresolved' in (p,q): continue
            d=r['h']-l['h']
            # Both competing states must be converged at each end of an energy
            # crossing. Otherwise only the candidate ordering changes.
            common=set(l['energies']) & set(r['energies'])
            competing=p in common and q in common
            if d>.026: refine.append([l['a'],round((l['h']+r['h'])/2,5)])
            if competing and d<=.055:
                brackets.append(dict(a=l['a'],lo=l['h'],hi=r['h'],below=p,above=q))
    return brackets,refine

if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--plan',type=Path)
    args=arg.parse_args()
    pts=load()
    brackets,refine=segments(pts)
    if args.plan: args.plan.write_text(json.dumps(refine))
    data=dict(points=list(pts.values()),brackets=brackets)
    (HERE/'summary.json').write_text(json.dumps(data,allow_nan=False,separators=(',',':'))+'\n')
    print(len(pts),Counter(p['family'] for p in pts.values()),len(brackets),len(refine))
