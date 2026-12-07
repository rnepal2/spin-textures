"""Dose and finite-size check of the paired stochastic gradient pilot."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import tempfile

import numpy as np
from scipy.stats import linregress

from gradient_gate import build, center, compact, evolve, mean_ci, profile, summarize, track
from thermal_gate import MAT, REVISION, relaxed
from src.atomistic import TriangularLattice


def block(engine, meta, args, executor):
    initial, record = relaxed(args.size, 4.)
    _, j0 = center(initial)
    lattice = TriangularLattice(args.size, args.size, True)
    period = args.size*MAT.spacing_nm*np.sqrt(3)/2

    def replay(seed, amplitude, dt):
        bath = profile(args.size, j0, 25., amplitude)
        return track(evolve(engine, initial, bath, dt, args.horizon, 1., seed, 4.), lattice, 1.)

    # The uniform path is reused across dose contrasts, not counted as a new run.
    cache = {}
    records = {}
    endpoints = {}
    for amplitude in args.amplitudes:
        cohorts = []
        for spacing, n in ((.002, args.seeds), (.001, args.refine if amplitude in args.fine else 0)):
            if not n:
                continue
            keys = list(range(args.seed,args.seed+n))
            for key in keys:
                for a in (-amplitude,0.,amplitude):
                    k = key,a,spacing
                    if k not in cache:
                        cache[k] = executor.submit(replay,key,a,spacing)
            packs = [
                dict(seed=key,runs=[cache[key,a,spacing].result() for a in (-amplitude,0.,amplitude)])
                for key in keys
            ]
            cohorts.append(dict(dt_ps=spacing,triplets=packs,summary=summarize(packs)))
            print(f'{args.size:2} {amplitude:g} K amp {spacing*1000:g} fs n={n}:',
                  cohorts[-1]['summary'],flush=True)
            endpoints[amplitude,spacing] = {
                p['seed']: [r['trace'][-1]['xy_nm'] for r in p['runs']] for p in packs}
        # Some trajectory objects are reused between doses; copy before compacting.
        import copy
        records[str(amplitude)] = compact(dict(cohorts=copy.deepcopy(cohorts)))
        save = dict(size=args.size, horizon_ps=args.horizon, cadence_ps=1., mean_K=25.,
                    B_T=4., persistence_ps=2., onset_window_ps=args.horizon-2.,
                    period_nm=float(period), steps=sorted({g["dt_ps"] for d in records.values() for g in d["cohorts"]}), initial=record,
                    engine=meta, spirit_revision=REVISION, dose=records)
        tmp=args.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(save,separators=(',',':'),allow_nan=False)+'\n')
        tmp.replace(args.out)

    slopes = [2*np.pi*a/period for a in args.amplitudes]
    y = []
    # Compare dose response on common complete seeds. Estimate each seed's
    # across-dose slope using an intercept; then interval across seeds.
    for key in range(args.seed,args.seed+args.seeds):
        vector = [endpoints[a,.002][key] for a in args.amplitudes]
        if all(all(x is not None for x in v) for v in vector):
            contrasts = [(np.array(v[2])-v[0])/2 for v in vector]
            y.append([linregress(slopes, np.array(contrasts)[:,j]).slope for j in range(2)])
    save['paired_dose_slope_nm_per_K_per_nm'] = mean_ci(y) if len(slopes)>1 else None
    tmp=args.out.with_suffix('.tmp')
    tmp.write_text(json.dumps(save,separators=(',',':'),allow_nan=False)+'\n')
    tmp.replace(args.out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--size',type=int,default=36)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--seeds',type=int,default=10)
    p.add_argument('--refine',type=int,default=4)
    p.add_argument('--seed',type=int,default=231701)
    p.add_argument('--horizon',type=float,default=32.)
    p.add_argument('--amplitudes',type=float,nargs='+',default=(3.,6.,12.,1.5))
    p.add_argument('--fine',type=float,nargs='*',default=(3.,))
    a = p.parse_args()
    if not(a.horizon>2 and 1<=a.seeds and 0<=a.refine<=a.seeds and
           len(set(a.amplitudes))==len(a.amplitudes) and
           all(0<b<25 for b in a.amplitudes)):
        p.error('Need controllable positive temperatures and follow-up window.')
    with tempfile.TemporaryDirectory() as d, ThreadPoolExecutor(max_workers=a.workers) as e:
        engine=Path(d)/'gradient'
        block(engine,build(engine),a,e)


if __name__=='__main__':
    main()
