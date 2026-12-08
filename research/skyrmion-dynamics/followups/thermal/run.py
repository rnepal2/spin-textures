"""Independent bounded field brackets at 18ps and 36ps, with periodic controls."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
import json,time
from pathlib import Path
import tempfile
from thermal_gate import build,relaxed,summarize,REVISION
from src.atomistic import TriangularLattice
GRID={10:[7,7.25,7.5,7.75],20:[6.5,6.75,7,7.25],30:[5.75,6,6.25,6.5],40:[5.25,5.5,5.75,6]}
CONTROL=[(20,7),(40,5.75)]
N=40
NC=12
HORIZON=38.
CADENCE=.4
def key(j,i):
    return 39190400+128*j+i
def main(output,workers):
    grid=[(t,b) for t,bs in GRID.items() for b in bs]
    plan=[(48,t,b,.002,j,i) for i in range(N) for j,(t,b) in enumerate(grid)]
    plan.extend((n,t,b,dt,grid.index((t,b)),i) for i in range(NC) for t,b in CONTROL for n,dt in ((48,.001),(64,.002)))
    # Distinct seed streams for different sizes. Match finer timestep to its primary trajectory.
    output.mkdir(exist_ok=True)
    ck=output/'runs.jsonl'
    prior={}
    if ck.exists():
        for l in ck.read_text().splitlines():
            z=json.loads(l); slot=tuple(z['slot'])
            if slot in prior or slot not in plan:
                raise ValueError(f'Checkpoint has duplicate or unexpected slot {slot}')
            prior[slot]=z['row']
    starts={}
    lattices={n:TriangularLattice(n,n,True) for n in (48,64)}
    with tempfile.TemporaryDirectory() as d:
        engine=Path(d)/'heun'
        meta=build(engine)
        for n,b in sorted({(n,b) for n,t,b,dt,j,i in plan}):
            starts[n,b]=relaxed(n,b)
        protocol=output/'protocol.json'
        current=json.dumps(dict(grid=GRID,horizon=HORIZON,cadence=CADENCE,n=N,control_n=NC,engine=meta,spirit_revision=REVISION,starts={f'{n}:{b:g}':v[1] for (n,b),v in starts.items()}),indent=2)+'\n'
        if protocol.exists() and json.loads(protocol.read_text())!=json.loads(current):
            raise ValueError('Protocol/engine/source field initializer fingerprint changed; cannot resume')
        protocol.write_text(current)
        t0=time.monotonic()
        with ThreadPoolExecutor(max_workers=workers) as ex, ck.open('a',buffering=1) as f:
            tasks={ex.submit(summarize,engine,starts[n,b][0],lattices[n],b,t,dt,HORIZON,CADENCE,key(j,i)+(10000 if n==64 else 0)):(n,t,b,dt,j,i) for n,t,b,dt,j,i in plan if (n,t,b,dt,j,i) not in prior}
            print(f'{len(tasks)} trajectories queued; {len(prior)} already complete',flush=True)
            for k,job in enumerate(as_completed(tasks),1):
                row=job.result(); slot=tasks[job]
                f.write(json.dumps(dict(slot=slot,row=row),allow_nan=False,separators=(',',':'))+'\n')
                if k==1 or k%16==0 or k==len(tasks):
                    print(f'{k}/{len(tasks)} in {time.monotonic()-t0:.1f}s',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=Path(__file__).parent)
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args(); main(a.out,a.workers)
