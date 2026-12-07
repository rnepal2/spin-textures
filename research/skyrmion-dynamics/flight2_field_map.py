"""Zero-T bulk perpendicular-field pulse map, retaining all observed outcome flips."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import tempfile

from flight_field_gate import initialize, library, run

FIELDS = (5., 6., 6.5, 7., 7.25, 7.5, 7.75, 8., 8.25, 8.5, 9., 9.5, 10.)
FOCUS_FIELDS = (6.125, 6.25, 6.375, 6.75, 6.875, 7.125, 7.375, 7.625, 7.875, 8.125, 8.375)
WIDTHS = (.25, .5, .75, 1., 1.25, 1.5, 2., 3., 4., 6., 8., 12., 16.)


def new_crossings(rows, variable="pulse_window_ps"):
    """Adjacent, tested unlike outcomes; unresolved points never get interpolated."""
    edge = []
    ordered = sorted(rows, key=lambda x: x[variable])
    for left, right in zip(ordered, ordered[1:]):
        if {left["outcome"],right["outcome"]} == {"retained","lost"}:
            edge.append((left[variable],right[variable]))
    return edge


def parse(path):
    if path.exists():
        return [json.loads(x) for x in path.read_text().splitlines() if x.strip()]
    return []


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("checkpoint",type=Path)
    p.add_argument("--mode",choices=["grid","refine","converge","focus","amplitude","recovery"],default="grid")
    p.add_argument("--workers",type=int,choices=(1,2,3),default=2)
    args=p.parse_args()
    path=args.checkpoint
    path.parent.mkdir(exist_ok=True,parents=True)
    cached=parse(path)
    getkey=lambda x:(x["peak_T"],x["pulse_window_ps"],x["size"],x["dt_ps"],x["recovery_ps"])
    done={getkey(x):x for x in cached}
    sizes={48,64,96} if args.mode in ("converge","recovery") else {48}
    initial={n:initialize(n) for n in sorted(sizes)}
    hashes={n:hashlib.sha256(a.tobytes()).hexdigest() for n,(_,a) in initial.items()}
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(max_workers=args.workers) as pool, path.open('a',buffering=1) as sink:
        lib=library(Path(tmp)/"field-map.so")
        def simulate(case):
            peak,w,n,dt,t=case
            try:
                result,_=run(lib,*initial[n],dt,0,w,top=peak,recovery=t,cadence=.1)
            except AssertionError as exc:
                if not (len(exc.args)==1 and isinstance(exc.args[0],tuple) and len(exc.args[0])==4):
                    raise
                result=dict(size=n,dt_ps=dt,ramp_ps=0,pulse_window_ps=w,peak_T=peak,recovery_ps=t,
                            outcome="unresolved",final_observation=exc.args[0][-1],sampled_jump_brackets_ps=[])
            result.pop("rows",None)
            result["initial_sha256"]=hashes[n]
            return result
        def batch(cases):
            todo=list(dict.fromkeys(c for c in cases if c not in done))
            for case,result in zip(todo,pool.map(simulate,todo)):
                sink.write(json.dumps(result,separators=(",",":"),allow_nan=False)+"\n")
                done[case]=result
                print(*case,result["outcome"],result["sampled_jump_brackets_ps"],flush=True)
        if args.mode=="grid":
            # Interleave fields at each duration so partial checkpoints are useful.
            batch((b,w,48,.002,10.) for w in WIDTHS for b in FIELDS)
        if args.mode=="amplitude":
            selected=(.75,1.,1.25,2.,4.,8.,16.)
            for _ in range(10):
                cases=[]
                for w in selected:
                    records=[r for (b,p,n,dt,t),r in done.items() if (p,n,dt,t)==(w,48,.002,10.)]
                    cases += [(round((l+h)/2,3),w,48,.002,10.)
                              for l,h in new_crossings(records,"peak_T") if h-l>.031]
                if not cases:
                    break
                batch(cases)
        if args.mode=="recovery":
            sample=[(b,w,48,.002,40.) for (b,w,n,dt,t),r in done.items()
                    if (n,dt,t)==(48,.002,10.) and r["outcome"]=="unresolved"]
            for b in (6.5,6.75,7.,7.25,7.5,7.75,8.,8.5,9.,10.):
                records=[r for (p,w,n,dt,t),r in done.items() if (p,n,dt,t)==(b,48,.002,10.)]
                for l,h in new_crossings(records):
                    sample += [(b,w,48,.002,40.) for w in (l,h)]
            # Independent recovery-window and engine-resolution controls around
            # the low-field transition, evaluated at all three sample widths.
            for b in (6.438,6.454):
                for w in (4.,8.,16.):
                    if (b,w,48,.002,10.) in done:
                        sample += [(b,w,48,.002,40.),(b,w,64,.001,20.)]
                if (b,4.,48,.002,10.) in done:
                    sample += [(b,4.,96,.001,20.),(b,4.,64,.0005,20.)]
            batch(sample)
        if args.mode in ("refine","focus","converge"):
            fields=FIELDS if args.mode in ("refine","converge") else FOCUS_FIELDS
            if args.mode=="focus":
                batch((b,w,48,.002,10.) for w in (.75,1.25,1.75,2.25,3.,4.,6.,8.,12.,16.) for b in fields)
            def rows(b):
                return [r for (B,w,n,dt,t),r in done.items() if (B,n,dt,t)==(b,48,.002,10.)]
            if args.mode in ("refine","focus"):
                # Round to 0.01 ps; both 2fs and sub-fs grids align exactly.
                for _ in range(9):
                    cases=[(b,round((l+h)/2,2),48,.002,10.) for b in fields for l,h in new_crossings(rows(b)) if h-l>.041]
                    if not cases:
                        break
                    batch(cases)
            else:
                cases=[]
                # Match the field-time area 4.5 T ps across three pulse shapes.
                cases += [(b,w,n,dt,t) for b,w in ((7.,1.5),(8.5,1.),(10.,.75))
                          for n,dt,t in ((64,.001,20.),(64,.0005,20.))]
                for b in (6.5,7.,7.25,7.5,7.75,8.,8.5,9.):
                    edges=new_crossings(rows(b))
                    for lo,hi in edges[:2]:
                        cases += [(b,w,n,dt,t) for (n,dt,t) in ((48,.001,20.),(64,.001,20.),(96,.001,20.),(64,.0005,20.)) for w in (lo,hi)]
                batch(cases)


if __name__=="__main__":
    main()
