"""Sweep signed field-equivalent damping-like torque at fixed 4 T bias."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from current_gate import ALPHA, BIAS, MAT, POL, integrate, load_kernel
from src.atomistic import TriangularLattice


GEOMETRIES = [('periodic', 48), ('open', 48), ('open', 64)]
AMPLITUDES = (0., .005, -.005, .02, -.02, .05, -.05, .1, -.1, .2, -.2, .5, -.5, 1., -1.)
TRANSPORT = [(g, w, b, 80, 24, .004) for g, w in GEOMETRIES for b in AMPLITUDES]
AUDIT = [(g, w, b, 80, 24, .002) for g, w in GEOMETRIES for b in (.05, -.2, 1.)]
STRONG = [('periodic', 48, b, p, 40, step) for b, p, step in
          [(1.5, 60, .004), (-1.5, 60, .004), (2., 60, .004), (-2., 60, .004),
           (3., 60, .004), (-3., 60, .004), (2., 60, .002), (3., 60, .002),
           (3., 60, .001), (3., 120, .004), (3., 120, .002)]]
CADENCE = 1.
COLS = ('time_ps','Q','dx_nm','dy_nm','outward_charge','charge_balance_residual',
        'core_edge_distance_nm','min_mz','background_min_mz','max_spin_difference_from_background')


def position_interval(rows, start, stop):
    fits = [r for r in rows if start <= r['time_ps'] <= stop]
    # Charge is not a shape indicator on its own; this also requires a tracked core.
    if not fits or any(r['dx_nm'] is None or abs(r['Q'] + 1.) > .05 for r in fits):
        return None
    t = np.array([r['time_ps'] for r in fits])
    xy = np.array([[r['dx_nm'],r['dy_nm']] for r in fits])
    slopes, intercept = np.linalg.lstsq(np.stack([t, np.ones(t.size)],axis=1),xy,rcond=None)[0]
    return dict(vx_nm_ps=float(slopes[0]),vy_nm_ps=float(slopes[1]),
                speed_m_s=float(1000*np.linalg.norm(slopes)),
                angle_deg=float(np.rad2deg(np.arctan2(slopes[1],slopes[0]))),
                rms_fit_residual_nm=float(np.sqrt(np.mean(np.sum((xy-t[:, None]*slopes-intercept)**2,axis=1)))),
                fit_ps=[start,stop])


def run(case, kernel, work, snapshot=False):
    g,w,b,p,r,step = case
    key = f'{g}-{w}-{b:+g}-{p}ps-{step*1000:g}fs'
    if r not in (24,40):
        key += f'-r{r}'
    out = work/f'{key}.json'
    snap = work/f'{key}.npz' if snapshot else None
    if out.exists() and (not snapshot or snap.exists()):
        return json.loads(out.read_text())
    data = integrate(TriangularLattice(48,w,(True,g=='periodic')), kernel, step, b,p,r,CADENCE,snap)
    rows = data.pop('rows')
    endpoint = next(x for x in rows if abs(x['time_ps']-p)<1e-8)
    half = next(([x['time_ps'],y['time_ps']] for x,y in zip(rows,rows[1:])
                 if abs(x['Q'])>=.5 and abs(y['Q'])<.5),None)
    data.update(across=g, fit_6_18ps=position_interval(rows,6,18) if b else None,
                fit_20_60ps=position_interval(rows,20,min(60,p)) if b else None,
                pulse_end=endpoint,final=rows[-1],half_Q_crossing_ps=half,
                max_abs_Q_drift_during_fit=max(abs(x['Q']+1) for x in rows if 6 <= x['time_ps'] <= 18),
                max_charge_balance=max(abs(x['charge_balance_residual']) for x in rows),
                trace=[[x[k] for k in COLS] for x in rows])
    tmp=out.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,separators=(',',':'),allow_nan=False)+'\n')
    tmp.replace(out)
    print(key,data['classification'],half,endpoint['Q'],data['fit_6_18ps'],flush=True)
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--group',choices=('all','transport','audit','strong','movie','recovery'),default='all')
    a=p.parse_args()
    a.work.mkdir(parents=True,exist_ok=True)
    kernel=load_kernel(a.work/'flight2_torque_kernel.so')
    all_cases=TRANSPORT + AUDIT + STRONG
    movie_cases=[('periodic',48,1.,36,80,.004),('open',48,1.,36,80,.004)]
    recovery_cases=[('open',w,sign*.5,80,120,.004) for w in (48,64) for sign in (1,-1)]
    recovery_cases.append(('open',48,.5,80,120,.002))
    cases={'all':all_cases,'transport':TRANSPORT,'audit':AUDIT,'strong':STRONG,'movie':movie_cases,'recovery':recovery_cases}[a.group]
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        rows=list(pool.map(lambda c:run(c,kernel,a.work,a.group=='movie'),cases))
    out=dict(field_T=BIAS,damping=ALPHA,lattice_spacing_nm=MAT.spacing_nm,polarization=POL,
             trace_columns=COLS,summary='Torque amplitude is a field equivalent, not applied B or device current.',
             cases=rows)
    a.out.write_text(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n')


if __name__=='__main__':
    main()
