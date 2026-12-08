"""Audit all checkpoints and derive two-window statistics without interpolating gaps."""
from collections import defaultdict
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.stats import beta
from run import GRID,CONTROL,N,NC,HORIZON,CADENCE,key
from thermal_gate import loss

W=(18., 36.)
A=.05
FAMILY=2*sum(map(len,GRID.values()))

def interval(k,n,alpha=A):
    return [float(beta.ppf(alpha/2,k,n-k+1)) if k else 0.,
            float(beta.ppf(1-alpha/2,k+1,n-k)) if k<n else 1.]

def event(row,w):
    return row['observed'] and row['time_ps'] <= w+1e-8

def summarize(group):
    n=len(group)
    events=[sum(event(row,w) for row in group) for w in W]
    new=events[1]-events[0]
    return dict(n=n,windows=[dict(window_ps=w,k=k,proportion=k/n,pointwise95=interval(k,n),
                                  simultaneous95=interval(k,n,A/FAMILY)) for w,k in zip(W,events)],
                additional_events=new,additional_event_fraction=new/n,additional_pointwise95=interval(new,n),
                post_loss_full_Q_reappearance=sum(
                    row['observed'] and any(abs(x)>=.5 for x in row['Q'][round(row['confirmed_at_ps']/CADENCE)+1:])
                    for row in group))

def bracket(rows,idx):
    low=[r['field_T'] for r in rows if r['windows'][idx]['simultaneous95'][1]<.5]
    high=[r['field_T'] for r in rows if r['windows'][idx]['simultaneous95'][0]>.5]
    lower=max(low) if low else None
    upper=min(high) if high else None
    return dict(lower_T=lower,upper_T=upper,resolved=(lower is not None and upper is not None and lower<upper))

def load(path,partial):
    grid=[(t,b) for t,bs in GRID.items() for b in bs]
    expected={(48,t,b,.002,j,i) for i in range(N) for j,(t,b) in enumerate(grid)}
    expected.update((n,t,b,dt,grid.index((t,b)),i) for i in range(NC) for t,b in CONTROL for n,dt in ((48,.001),(64,.002)))
    variables=defaultdict(dict)
    unique=set()
    original=set()
    prior_roots=path.parent/'flight2-heat'
    for prior in (prior_roots/'checkpoint.jsonl',prior_roots/'refine-checkpoint.jsonl'):
        if prior.exists():
            for line in prior.read_text().splitlines():
                row=json.loads(line).get('row')
                if row: original.add(row['seed'])
    for line in (path/'runs.jsonl').read_text().splitlines():
        raw=json.loads(line)
        n,t,b,dt,j,i=slot=tuple(raw['slot']); row=raw['row']
        assert slot in expected and slot not in unique
        unique.add(slot)
        assert row['seed']==key(j,i)+(10000 if n==64 else 0) and row['seed'] not in original
        q=row['Q']
        assert len(q)==round(HORIZON/CADENCE)+1 and q[0]==-1
        newloss=loss(q,CADENCE)
        assert all(row[k]==v for k,v in newloss.items()), (newloss,row)
        assert row['max_unit_norm_error'] < 1e-12
        variables[n,t,b,dt][i]=row
    if not partial: assert unique==expected,(len(unique),len(expected))
    return variables,len(unique),len(expected)

def analyze(path,partial=False):
    groups,num,total=load(path,partial)
    results=[]
    checks=[]
    cell=list(groups[48,20,7,.002].values())
    curve=[]
    for i in range(round(W[-1]/CADENCE)+1):
        if not cell: break
        w=i*CADENCE
        k=sum(event(row,w) for row in cell)
        curve.append(dict(time_ps=w,k=k,n=len(cell),fraction=k/len(cell),pointwise95=interval(k,len(cell))))
    for t,bs in GRID.items():
        temperature=[]
        for b in bs:
            key0=(48,t,b,.002)
            if key0 not in groups: continue
            temperature.append(dict(field_T=b,**summarize(list(groups[key0].values()))))
        if temperature:
            results.append(dict(temperature_K=t,fields=temperature,
                                brackets=[dict(window_ps=w,**bracket(temperature,i)) for i,w in enumerate(W)]))
    for t,b in CONTROL:
        for n,dt in ((48,.001),(64,.002)):
            a,c=groups[48,t,b,.002],groups[n,t,b,dt]
            if not c: continue
            ids=set(a)&set(c)
            agreement=None
            if n==48 and ids:
                agreement=[dict(window_ps=w,matched=len(ids),
                                both_events=sum(event(a[i],w) and event(c[i],w) for i in ids),
                                coarse_only=sum(event(a[i],w) and not event(c[i],w) for i in ids),
                                fine_only=sum(event(c[i],w) and not event(a[i],w) for i in ids),
                                neither=sum(not event(a[i],w) and not event(c[i],w) for i in ids))
                           for w in W]
            checks.append(dict(temperature_K=t,field_T=b,size=n,dt_ps=dt,endpoint_agreement=agreement,
                               **summarize(list(c.values()))))
    out=dict(trajectory_count=num,planned_count=total,primary_ci_method='two-sided exact Clopper-Pearson; familywise 95% Bonferroni over 16 tested cells × two windows; independent cohort only; marked points not a continuous boundary',primary=results,controls=checks,representative_curve=dict(temperature_K=20,field_T=7,counts=curve))
    return out

def export(path,data):
    (path/'summary.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    cols='temperature_K field_T window_ps n k proportion pointwise95_low pointwise95_high simultaneous95_low simultaneous95_high'.split()
    with (path/'endpoints.csv').open('w') as f:
        csv.writer(f,lineterminator='\n').writerow(cols)
        writer=csv.writer(f,lineterminator='\n')
        for t in data['primary']:
            for b in t['fields']:
                for w in b['windows']:
                    writer.writerow([t['temperature_K'],b['field_T'],w['window_ps'],b['n'],w['k'],w['proportion'],*w['pointwise95'],*w['simultaneous95']])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dir',type=Path,default=Path(__file__).parent)
    p.add_argument('--partial',action='store_true')
    a=p.parse_args()
    d=analyze(a.dir,a.partial)
    for row in d['primary']:
        print(row['temperature_K'],[(c['field_T'],c['n'],*[w['k'] for w in c['windows']]) for c in row['fields']],row['brackets'])
    if a.partial:
        print(f'Incomplete: {d["trajectory_count"]}/{d["planned_count"]}')
    else:
        export(a.dir,d)
