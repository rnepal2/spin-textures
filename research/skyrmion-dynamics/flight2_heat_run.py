"""Fixed-design periodic field × temperature quench map; resumable by trajectory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

from flight_heat_run import cohort
from thermal_gate import build, relaxed, summarize, REVISION, HERE, MAT
from src.atomistic import TriangularLattice

FIELDS = (4., 5., 6., 6.5, 7., 7.5, 8.)
TEMPS = (10., 20., 30., 40., 60.)
N = 24
HORIZON, CADENCE, PERSIST = 20., .4, 2.
PAIRS = ((7., 30.), (8., 10.), (6., 60.))
SIZE = ((7.,30.), (6.,60.))

def plan(count):
    base = [(48,b,t,.002,count,'primary') for b in FIELDS for t in TEMPS]
    runs = base + [(48,b,0.,.002,1,'zero_noise') for b in FIELDS]
    runs += [(48,b,t,.001,min(8,count),'paired_dt') for b,t in PAIRS]
    runs += [(64,b,t,.002,min(12,count),'size') for b,t in SIZE]
    return runs

def key(n,b,t,dt,role,i):
    # Encoded field and temperature are injective on the fixed design.
    # The paired check deliberately matches the first eight primary seeds.
    return 7000000 + int(b*2)*100000 + int(t)*100 + i + (5000000 if role=='size' else 0)

def spec():
    return dict(spirit_revision=REVISION, boundary='periodic in both directions', damping=.1,
                field_protocol='fixed field during dynamics, trained initial state at same field',
                initialization='zero-temperature field-continuation branch; instantaneous uniform thermal-noise switch at t=0',
                horizon_ps=HORIZON, observe_onset_through_ps=HORIZON-PERSIST,
                sample_cadence_ps=CADENCE,
                loss_rule='first sampled abs(Q)<0.5 confirmed at every sample for the next 2 ps',
                material={x:getattr(MAT,x) for x in ('exchange_mev','dmi_mev','anisotropy_mev','moment_bohr')})

def main(output,checkpoint,workers,count):
    if not 1<=count<=N or not 1<=workers:
        raise ValueError('invalid members/workers')
    cases=plan(count)
    header=spec()
    previous={}
    if checkpoint.exists():
        with checkpoint.open() as fh:
            for line in fh:
                r=json.loads(line)
                if not previous and 'spec' in r and r['spec'] != header:
                    raise ValueError('checkpoint spec mismatch')
                if 'slot' in r:
                    if tuple(r['slot']) in previous:
                        raise ValueError('duplicate checkpoint row')
                    previous[tuple(r['slot'])]=r['row']
    else:
        checkpoint.write_text(json.dumps({'spec':header},allow_nan=False)+'\n')
    starts={}
    lattices={n:TriangularLattice(n,n,True) for n in (48,64)}
    for n,b in sorted({(n,b) for n,b,*_ in cases}):
        starts[n,b]=relaxed(n,b)
        print('init', n,b, starts[n,b][1], flush=True)
    with tempfile.TemporaryDirectory() as tmp, checkpoint.open('a',buffering=1) as ck:
        engine=Path(tmp)/'heun'
        metadata=build(engine)
        print('starting',sum(c[4] for c in cases)-len(previous),'new trajectories',flush=True)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            # Process in complete multi-condition rounds to keep prefixes balanced.
            for i in range(count):
                jobs={}
                for n,b,t,dt,nseed,role in cases:
                    slot=(n,b,t,dt,role,i)
                    if i>=nseed or slot in previous:
                        continue
                    jobs[slot]=pool.submit(summarize,engine,starts[n,b][0],lattices[n],
                                           b,t,dt,HORIZON,CADENCE,key(*slot))
                for slot,f in jobs.items():
                    row=f.result()
                    ck.write(json.dumps({'slot':slot,'row':row},separators=(',',':'),allow_nan=False)+'\n')
                    previous[slot]=row
                print(f'balanced prefix {i+1}/{count}; completed {len(previous)}',flush=True)
                if i+1 in (1,4,8,12,16,20,count):
                    data=dict(header, schema_version=1, engine=metadata, intended_members=N,
                              primary_prefix=i+1, initial_states={f'{n}:{b:g}':v[1] for (n,b),v in starts.items()},
                              cohorts=[])
                    for n,b,t,dt,nseed,role in cases:
                        take=min(nseed,i+1)
                        rows={j:previous[n,b,t,dt,role,j] for j in range(take)}
                        data['cohorts'].append(dict(cohort((n,b,t,dt,take),rows),role=role))
                    temp=output.with_suffix('.tmp')
                    temp.write_text(json.dumps(data,separators=(',',':'),allow_nan=False)+'\n')
                    temp.replace(output)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('checkpoint',type=Path)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--members',type=int,default=N)
    a=p.parse_args()
    main(a.output,a.checkpoint,a.workers,a.members)
