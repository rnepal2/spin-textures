"""Seeded follow-up for finite-window survival, with paired numerical checks."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import tempfile

import numpy as np
from thermal_gate import build, relaxed, summarize, survival, endpoint_interval, REVISION
from src.atomistic import TriangularLattice


def run(output, workers=2, members=24, prefix=12):
    if members < 8 or workers < 1 or prefix < 0:
        raise ValueError("Need at least eight seeds and one worker")
    # Calls with members <= prefix already write their full matrix.
    prefix = prefix if 0 < prefix < members else 0
    prefix_saved = False
    # Pairs share initial seed and Brownian stream across resolutions only.
    cohorts = []
    cases = [(n, b, t, dt, count) for n,b,t,dt,count in [
        (48,4,20,.002,members),(48,7,20,.002,members),
        (48,4,40,.002,members),(48,7,40,.002,members),
        (48,7,20,.001,8),(48,7,40,.001,8),
        (64,7,20,.002,8),(64,7,40,.002,8),
        (48,7,0,.002,1),
    ]]
    starts = {(n, b): relaxed(n,b) for n,b in sorted({(n,b) for n,b,_,_,_ in cases})}
    horizon, cadence = 20., .4
    with tempfile.TemporaryDirectory() as t:
        engine=Path(t)/"heun"
        meta=build(engine)
        local={n:TriangularLattice(n,n,True) for n,_ in starts}
        arrays=[{} for _ in cases]
        work=[]
        for k in range(members):
            for i,(n,b,temp,dt,count) in enumerate(cases):
                if k < count:
                    rng=571103+int(b)*100000+int(temp)*1000+k
                    work.append((i,n,b,temp,dt,rng))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures={pool.submit(summarize,engine,starts[n,b][0],local[n],
                                 b,temp,dt,horizon,cadence,rng):(i,rng)
                     for i,n,b,temp,dt,rng in work}
            for f in as_completed(futures):
                i,rng=futures[f]
                a=arrays[i]
                a[rng]=f.result()
                n,b,temp,dt,count=cases[i]
                if len(a)==count:
                    print(f"{n=} {b=} {temp=} {dt=} {sum(r['observed'] for r in a.values())}/{count}",flush=True)
                    cohorts.append(cohort(cases[i],a))
                    save(output,cohorts,meta,starts)
                if prefix and not prefix_saved:
                    primary=cases[:4]
                    required=[set(range(571103+int(b)*100000+int(temp)*1000,
                                        571103+int(b)*100000+int(temp)*1000+prefix))
                              for n,b,temp,dt,count in primary]
                    if all(keys <= arrays[j].keys() for j,keys in enumerate(required)) and all(
                            len(arrays[j])==cases[j][-1] for j in range(4,len(cases))):
                        balanced=[cohort((*c[:-1],prefix),{k:arrays[j][k] for k in required[j]})
                                  for j,c in enumerate(primary)]
                        balanced.extend(cohort(c,arrays[j]) for j,c in enumerate(cases[4:],4))
                        save(output.with_name(output.stem+"-prefix.json"),balanced,meta,starts,
                             checkpoint=True)
                        prefix_saved=True
    return cohorts


def cohort(case, raw):
    n,b,temp,dt,count=case
    rows=[]
    for r in sorted(raw.values(),key=lambda r:r["seed"]):
        summary={k:v for k,v in r.items() if k!="Q"}
        indices=[q for q,v in enumerate(r["Q"]) if abs(v)<.5]
        summary["samples_below_half_charge"]=indices
        summary["final_Q"]=r["Q"][-1]
        rows.append(summary)
    d=sum(r["observed"] for r in rows)
    return dict(size=n,field_T=b,temperature_K=temp,dt_ps=dt,
                n=count,events=d,event_fraction_ci95=endpoint_interval(d,count),
                survival=survival(rows),runs=rows)


def save(path,cohorts,meta,starts,checkpoint=False):
    data=dict(schema_version=1,spirit_revision=REVISION,model="periodic reference atomistic",
              horizon_ps=20.,observe_onset_through_ps=18.,sample_cadence_ps=.4,
              loss_rule="first sampled |Q|<0.5 sustained across samples spanning 2 ps",
              engine=meta,initial_states={f"{n}x{n}-{b}T":v[1] for (n,b),v in starts.items()},
              cohorts=sorted(cohorts,key=lambda c:(c["size"],c["field_T"],c["temperature_K"],-c["dt_ps"])))
    if checkpoint:
        data["predefined_balanced_prefix"] = True
    temp=path.with_suffix(path.suffix+".tmp")
    temp.write_text(json.dumps(data,separators=(",",":"),allow_nan=False)+"\n")
    temp.replace(path)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--members",type=int,default=24)
    p.add_argument("--prefix",type=int,default=12,
                   help="Write the first N seeds from each primary condition once balanced and checks complete; 0 disables.")
    a=p.parse_args()
    run(a.output,a.workers,a.members,a.prefix)
