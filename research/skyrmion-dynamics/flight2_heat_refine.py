"""Independent, exploratory midpoint cohorts selected using the n=4 preview."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import tempfile

from flight2_heat_run import HORIZON, CADENCE, N, spec
from flight_heat_run import cohort
from thermal_gate import build, relaxed, summarize
from src.atomistic import TriangularLattice

MIDPOINT = ((7.25,10),(6.75,20),(7.25,20),(6.25,30),(5.5,40))

def run(output,ck,workers,plan):
    lattice=TriangularLattice(48,48,True)
    previous={}
    if ck.exists():
        for line in ck.read_text().splitlines():
            r=json.loads(line)
            slot=tuple(r['slot'])
            if slot in previous:
                raise ValueError('duplicate slot')
            previous[slot]=r['row']
    states={b:relaxed(48,b) for b in sorted({b for b,t in MIDPOINT})}
    with tempfile.TemporaryDirectory() as d, ck.open('a',buffering=1) as log:
        engine=Path(d)/'heun'
        meta=build(engine)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for k in range(N):
                fut={}
                for j,(b,t) in enumerate(MIDPOINT):
                    slot=(b,t,k)
                    if slot in previous:
                        continue
                    seed=28203800+j*100+k
                    fut[slot]=pool.submit(summarize,engine,states[b][0],lattice,b,t,.002,
                                           HORIZON,CADENCE,seed)
                for slot,f in fut.items():
                    row=f.result()
                    log.write(json.dumps(dict(slot=slot,row=row),allow_nan=False,separators=(',',':'))+'\n')
                    previous[slot]=row
                if k+1 in (4,8,12,16,20,24):
                    result=dict(spec(),schema_version=1,engine=meta,
                                selection_notice='Independently seeded exploratory midpoints selected after n=4 main-grid preview. Nominal exact CIs are cellwise; no recomputed continuous contour.',
                                initial_states={f'{b:g}':v[1] for b,v in states.items()},design_preview_sha256=plan,
                                complete_prefix=k+1,cohorts=[])
                    for b,t in MIDPOINT:
                        rows={i:previous[b,t,i] for i in range(k+1)}
                        result['cohorts'].append(cohort((48,b,t,.002,k+1),rows))
                    tmp=output.with_suffix('.tmp')
                    tmp.write_text(json.dumps(result,allow_nan=False,separators=(',',':'))+'\n')
                    tmp.replace(output)
                    print(k+1,[(c['field_T'],c['temperature_K'],c['events']) for c in result['cohorts']],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    p.add_argument('checkpoint',type=Path)
    p.add_argument('n4_design_sha256')
    p.add_argument('--workers',type=int,default=3)
    a=p.parse_args()
    run(a.output,a.checkpoint,a.workers,a.n4_design_sha256)
