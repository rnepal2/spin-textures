"""Compact model-result table, including exact endpoint intervals and timing."""
import argparse
import csv
import json
from pathlib import Path

from flight2_heat_audit import audit
from flight2_heat_plot import series, counts


def columns(data):
    xs,ys,cells=series(data)
    timings={h:counts(cells,xs,ys,h) for h in (6,12,18)}
    out=[]
    for j,t in enumerate(ys):
        for i,b in enumerate(xs):
            c=cells[b,t]
            lo,hi=c['event_fraction_ci95']
            out.append(dict(field_T=b,temperature_K=t,n=c['n'],
                            lost_by_6ps=int(timings[6][j,i]),lost_by_12ps=int(timings[12][j,i]),
                            lost_by_18ps=int(timings[18][j,i]),loss_fraction_18ps=c['events']/c['n'],
                            cp95_lower_18ps=lo,cp95_upper_18ps=hi))
    return out


def null_summary(data):
    from itertools import groupby
    by_field={}
    for r in data['runs']:
        nonzero=[abs(v)>.5 for v in r['Q']]
        peak=max(abs(v) for v in r['Q'])
        longest=max(len(list(g)) for flag,g in groupby(nonzero) if flag) if any(nonzero) else 0
        b=f"{r['field_T']:g}T/{r['temp_K']:g}K"
        by_field.setdefault(b,[]).append(dict(seed=r['seed'],max_abs_Q=round(peak,7),
                            longest_nonzero_samples=longest,
                            persistent_nonzero=longest>=6,
                            min_mean_mz=min(r['population_magnetization_z'])))
    return by_field


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--nulls',type=Path,nargs='*',default=[])
    a=p.parse_args()
    d=json.loads(a.data.read_text())
    audit(d)
    vals=columns(d)
    with a.output.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=vals[0])
        writer.writeheader()
        writer.writerows(vals)
    for f in a.nulls:
        print(json.dumps(null_summary(json.loads(f.read_text())),indent=2))
