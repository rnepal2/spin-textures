#!/usr/bin/env python3
"""Reproduce the Meromorphy article from frozen data, or rerun selected simulations."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import zipfile

ROOT=Path(__file__).resolve().parent
REPO=ROOT.parents[2]
GATE=ROOT.parent
sys.path[:0]=[str(REPO),str(GATE),str(ROOT)]
# Deterministic, bounded numerical threading; all generated files are untracked.
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ.setdefault(key,'1')
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'build/mpl'))
import numpy as np

def save(out,name,value):
    out.mkdir(parents=True,exist_ok=True)
    path=out/name
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
    print(path,flush=True)

def setup():
    from scripts.field import OUT, LIB, library
    from current_gate import load_kernel
    OUT.mkdir(parents=True,exist_ok=True)
    fk=library(LIB)
    tk=load_kernel(OUT/'current.so')
    exe=OUT/'double_heun'
    subprocess.run([os.getenv('CXX','c++'),'-O3','-std=c++17',str(ROOT/'scripts/double_heun.cpp'),'-o',str(exe)],check=True)
    return fk,tk

def plot(out):
    from scripts import atlas_plot,breathing_plot
    atlas_plot.plot(out)
    breathing_plot.plot(out)

def movies(out):
    """Render exactly the archived spin projections used for the article movies."""
    out.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ,PYTHONPATH=os.pathsep.join([str(REPO),str(GATE),os.environ.get('PYTHONPATH','')]))
    for name in ('deformation','field','transport','torque'):
        subprocess.run([sys.executable,str(ROOT/'scripts'/f'movie_{name}.py'),str(out)],env=env,check=True)
    # Same original two clips; no re-encoding is required for their common
    # dimensions, frame rate and H.264 settings.
    (out/'transport-and-escape.mp4').replace(out/'transport-only.mp4')
    listing=out/'concat.txt'
    listing.write_text("file 'transport-only.mp4'\nfile 'torque-collapse.mp4'\n")
    subprocess.run(['ffmpeg','-v','error','-y','-f','concat','-safe','0','-i',str(listing),'-c','copy',str(out/'transport-and-escape.mp4')],check=True)
    listing.unlink()

def smoke(out,include_atlas=False):
    from scripts.field import read_state,run
    from scripts.thermal import run as warm
    from scripts.torque import torque_run
    from current_gate import audit
    from src.atomistic import TriangularLattice
    fk,tk=setup()
    audit_result=audit(tk)
    L,s,_=read_state(64)
    # Different separation, identical field pulses: the principal result.
    field=[run(fk,L,s,6.5,1.4,g,.001,recovery=12,cadence=.1) for g in (2.5,5.)]
    assert [r['outcome'] for r in field]==['retained','lost']
    np.testing.assert_allclose([r['work_meV'] for r in field],[44.53,98.58],atol=.12)
    # True interior torque erasure (not edge escape).
    torque=[torque_run(tk,TriangularLattice(64,64,True),s,b,4,.002,recovery=20,cad=.5) for b in (3.5,4.)]
    assert [r['outcome'] for r in torque]==['retained','lost']
    L,s,_=read_state(48)
    # Check one paired seed actually recorded in the archived warm ensemble.
    with zipfile.ZipFile(ROOT/'data/trajectory-evidence.zip') as z:
        old=[json.loads(x) for x in z.read('warm-n48-dt0.002-seed762119.jsonl').decode().splitlines()]
    chosen=[r for r in old if r['mode']=='double' and r['T_K']==20 and r['seed']==762120]
    chosen.sort(key=lambda r:r['gap_ps'])
    temp=[warm(L,s,6.5,1.4,r['gap_ps'],20,762120) for r in chosen]
    assert [r['outcome'] for r in temp]==[r['outcome'] for r in chosen]
    result=dict(field=[{k:r[k] for k in ('gap_ps','outcome','work_meV')} for r in field],
                torque=[{k:r[k] for k in ('torque_T','outcome')} for r in torque],
                thermal=[{k:r[k] for k in ('seed','gap_ps','outcome')} for r in temp],
                kernel_audit=audit_result)
    if include_atlas:
        from scripts.atlas_replay import replay
        # At 0 K, the bulk collapse control must be attributed to an interior event.
        a=replay(8.,0.,0,0)
        assert a['outcome']=='interior',a
        result['atlas_control']={k:a[k] for k in ('case','outcome','first','second')}
    save(out,'smoke.json',result)
    print('Numerical smoke checks passed.')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=ROOT/'outputs',help='write generated files here (default outputs/)')
    sub=p.add_subparsers(dest='command',required=True)
    sub.add_parser('verify',help='verify data hashes, article numbers and counts')
    sub.add_parser('figures',help='render both scientific plots using frozen numerical data')
    sub.add_parser('verify-render',help='compare decoded rendered pixels/frames to the article')
    sub.add_parser('movies',help='render three videos from frozen numerical frames (requires ffmpeg)')
    sm=sub.add_parser('smoke',help='rerun paired field, torque and thermal cases')
    sm.add_argument('--atlas',action='store_true',help='also integrate and audit an atlas control')
    f=sub.add_parser('field',help='rerun single or double field pulse')
    f.add_argument('--peak',type=float,required=True);f.add_argument('--second-peak',type=float)
    f.add_argument('--width',type=float,default=1.4);f.add_argument('--gap',type=float,default=2.5)
    f.add_argument('--size',type=int,default=64);f.add_argument('--dt',type=float,default=.001)
    f.add_argument('--recovery',type=float,default=20.);f.add_argument('--cadence',type=float,default=.1)
    f.add_argument('--single',action='store_true');f.add_argument('--frames',action='store_true')
    t=sub.add_parser('torque',help='rerun periodic torque pulse')
    t.add_argument('--amplitude',type=float,required=True);t.add_argument('--duration',type=float,default=4.)
    t.add_argument('--size',type=int,default=64);t.add_argument('--dt',type=float,default=.002)
    t.add_argument('--recovery',type=float,default=40.);t.add_argument('--cadence',type=float,default=.5)
    t.add_argument('--frames',action='store_true')
    h=sub.add_parser('thermal',help='rerun seeded finite-temperature double pulse')
    h.add_argument('--temperature',type=float,required=True);h.add_argument('--seed',type=int,required=True)
    h.add_argument('--gap',type=float,default=5.);h.add_argument('--peak',type=float,default=6.5)
    h.add_argument('--width',type=float,default=1.4);h.add_argument('--dt',type=float,choices=(.001,.002),default=.002)
    h.add_argument('--mode',choices=('double','single','baseline'),default='double')
    a=sub.add_parser('atlas',help='rerun an individual field-torque condition with original-core audit')
    a.add_argument('--field',type=float,required=True);a.add_argument('--torque',type=float,required=True)
    a.add_argument('--temperature',type=float,required=True);a.add_argument('--seed',type=int,required=True)
    a.add_argument('--cadence',type=float,choices=(.1,.2),default=.2)
    e=sub.add_parser('extract-evidence',help='extract archived original full diagnostic records')
    batch=sub.add_parser('ensemble',help='rerun a complete original cohort (compute-intensive)')
    batch.add_argument('cohort',choices=('field-grid','torque-grid','warm-pairs','breathing'))
    batch.add_argument('--workers',type=int,default=2)
    q=p.parse_args();out=q.output.resolve();out.mkdir(parents=True,exist_ok=True)
    if q.command=='verify':
        from scripts.verify import check
        save(out,'verified-counts.json',check())
    elif q.command=='verify-render':
        from scripts.verify import render_check
        render_check(out)
    elif q.command=='figures':plot(out)
    elif q.command=='movies':movies(out)
    elif q.command=='smoke':smoke(out,q.atlas)
    elif q.command=='extract-evidence':
        with zipfile.ZipFile(ROOT/'data/trajectory-evidence.zip') as z:z.extractall(out)
    elif q.command=='ensemble':
        from scripts.ensemble import replay
        fk,tk=setup()
        replay(q.cohort,out,fk,tk,q.workers)
    elif q.command=='atlas':
        from scripts.atlas_replay import replay
        save(out,'atlas.json',replay(q.field,q.torque,q.temperature,q.seed,q.cadence))
    else:
        from scripts.field import read_state,run
        fk,tk=setup()
        if q.command=='field':
            L,s,_=read_state(q.size)
            v=run(fk,L,s,q.peak,q.width,q.gap,q.dt,recovery=q.recovery,
                  cadence=q.cadence,single=q.single,peak2=q.second_peak,
                  save=out/'field-frames.npz' if q.frames else None)
        elif q.command=='torque':
            from scripts.torque import torque_run
            L,s,_=read_state(q.size)
            v=torque_run(tk,L,s,q.amplitude,q.duration,q.dt,recovery=q.recovery,
                         cad=q.cadence,save=out/'torque-frames.npz' if q.frames else None)
        else:
            from scripts.thermal import run as warm
            L,s,_=read_state(48)
            v=warm(L,s,q.peak,q.width,q.gap,q.temperature,q.seed,q.dt,
                   18.,2 if q.dt==.002 else 1,q.mode=='single',q.mode=='baseline')
        save(out,q.command+'.json',v)
        print(v['outcome'])

if __name__=='__main__':main()
