"""Compare field waveforms in the same triangular-film model and starting state."""
import argparse
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from numpy.ctypeslib import ndpointer
from spirit import simulation, state, system, version

from current_gate import Driver
from field_gate import MAT, REVISION, ROT, configure, seed, tangent
from src.atomistic import TriangularLattice


def library(path):
    source=Path(__file__).with_name("flight_field_kernel.cpp")
    subprocess.run(["c++","-O3","-std=c++17","-fPIC","-shared","-o",str(path),str(source)],check=True)
    lib=ct.CDLL(str(path))
    I=ndpointer(dtype=np.int32,flags="C_CONTIGUOUS")
    F=ndpointer(dtype=np.float64,flags="C_CONTIGUOUS")
    lib.flight_field_integrate.argtypes=[ct.c_int,ct.c_int,I,I,F,F,F,ct.c_double,ct.c_int,ct.c_double,ct.c_double]
    lib.flight_field_integrate.restype=ct.c_double
    return lib


def initialize(n):
    assert version.revision==REVISION
    L=TriangularLattice(n,n,True)
    with state.State(quiet=True) as p:
        configure(p,n,n,True,MAT,4)
        spins=system.get_spin_directions(p)
        spins[:]=seed(n,1/3).reshape(-1,3)@ROT.T
        simulation.start(p,simulation.METHOD_LLG,simulation.SOLVER_LBFGS_OSO,n_iterations=4000,n_iterations_log=4000)
        a=np.ascontiguousarray((spins@ROT).reshape(n,n,3))
    _,g=L.energy_gradient(a,MAT,4)
    assert abs(L.charge(a)+1)<1e-8 and np.max(np.linalg.norm(tangent(a,g),axis=-1))<2e-6
    return L,a


def run(lib,L,a,dt,ramp,width,top=8.,recovery=10.,cadence=.05,snap=False):
    assert 0<=ramp<=width
    D=Driver(L,lib)
    s=a.copy()
    obs=np.unique(np.round(np.r_[np.arange(0,width+recovery,cadence),ramp,width,width+recovery],9))
    assert np.max(np.abs(obs/dt-np.rint(obs/dt)))<1e-8
    pars=D.parameters(0.)
    def field(t):
        return top if ramp==0 else min(top,4+(top-4)*t/ramp)
    err,drift,prev,t0=0.,0.,None,0.
    rows=[]; states=[]
    for t1 in obs:
        if t1>t0:
            b0,b1=(4.,4.) if t0>=width else (field(t0),field(t1))
            steps=int(round((t1-t0)/dt))
            err=max(err,lib.flight_field_integrate(*D.kernel_args,pars,s,dt,steps,b0,b1))
            t0=t1
        B=4. if t1>=width else field(t1)
        energy=L.energy_gradient(s,MAT,B)[0].total_mev
        if prev and prev[1]==B:
            drift=max(drift,energy-prev[4])
        elif t1==width and prev and prev[1]==top and (ramp==0 or prev[0]>=ramp):
            # Test final high-field segment before the intentional switch.
            drift=max(drift,L.energy_gradient(s,MAT,top)[0].total_mev-prev[4])
        q=L.charge(s)
        radius=np.sqrt(np.sum(s[...,2]<0)*MAT.spacing_nm**2*np.sqrt(3)/(2*np.pi))
        row=[float(t1),float(B),float(q),float(radius),float(energy),float(np.min(s[...,2]))]
        rows.append(row); prev=row
        if snap: states.append(s.astype(np.float32))
    crossings=[[a[0],b[0]] for a,b in zip(rows[:-1],rows[1:]) if abs(a[2]-b[2])>.5]
    end=rows[-1]
    result="retained" if abs(end[2]+1)<1e-7 else "lost" if abs(end[2])<1e-7 and end[-1]>.99 else "unresolved"
    assert err<5e-8 and drift<2e-6,(err,drift)
    assert result!="unresolved",(ramp,width,dt,end)
    return dict(size=L.nx,dt_ps=dt, ramp_ps=ramp,pulse_window_ps=width,peak_T=top,recovery_ps=recovery,
                sampled_jump_brackets_ps=crossings,outcome=result,final_min_mz=end[-1],
                max_preprojection_norm_error=err,max_energy_increase_fixed_field_meV=drift,rows=rows),states


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("--matrix",choices=["base","size","snap","refine","dwell","rise_bracket","critical","width_bracket"],default="base")
    p.add_argument("--workers",type=int,default=2)
    args=p.parse_args()
    # n, dt, ramp, total drive window, peak. Appended 10 ps at 4 T in every case.
    if args.matrix=="base":
        cases=[(48,dt,r,16.,8.) for dt in (.002,.001) for r in (0.,.5,1.,2.,4.,8.,16.)]
        cases += [(48,dt,0.,w,8.) for dt in (.002,.001) for w in (.75,1.25,1.5,1.75,2.,4.)]
        cases += [(48,.002,0.,16.,4.)]
    elif args.matrix=="size":
        cases=[(n,dt,r,16.,8.) for n,dt in ((64,.001),(96,.001),(96,.0005)) for r in (0.,2.,8.)]
    elif args.matrix=="dwell":
        cases=[(48,dt,r,r+8.,8.) for dt in (.002,.001) for r in (0.,2.,4.,8.)]
    elif args.matrix=="rise_bracket":
        cases=[(48,.001,r,16.,8.) for r in (4.5,5.,5.5,6.,6.5)]
    elif args.matrix=="critical":
        cases=[(48,.001,r,16.,8.) for r in (4.1,4.2,4.3,4.4)]
        cases += [(64,dt,r,16.,8.) for r in (4.,4.5) for dt in (.002,.001)]
    elif args.matrix=="width_bracket":
        cases=[(48,.001,0.,w,8.) for w in (.85,.95,1.05,1.15)]
        cases += [(64,dt,0.,w,8.) for w in (.75,1.25) for dt in (.001,.0005)]
    elif args.matrix=="refine":
        cases=[(64,dt,r,w,8.) for dt in (.001,.0005) for r,w in ((0.,1.5),(0.,1.75),(.5,16.),(1.,16.))]
    else:
        cases=[(64,.001,r,16.,8.) for r in (0.,8.)]
    initial={n:initialize(n) for n in sorted({x[0] for x in cases})}
    report=dict(schema_version=1,spirit_initialization_revision=REVISION,
                initial_hashes={str(n):hashlib.sha256(a.tobytes()).hexdigest() for n,(_,a) in initial.items()},
                temperature_K=0.,gilbert_damping=.1,initial_bias_T=4.,
                rows_columns=["time_ps","B_T_right_continuous","Q","down_core_area_radius_nm","energy_meV","min_mz"],
                runs=[])
    with tempfile.TemporaryDirectory() as tmp:
        lib=library(Path(tmp)/"field.so")
        with ThreadPoolExecutor(args.workers) as pool:
            def task(c):
                n,dt,r,w,b=c
                return run(lib,*initial[n],dt,r,w,b,cadence=.05,snap=args.matrix=="snap")
            for record,frames in pool.map(task,cases):
                print(*(record[k] for k in ("size","dt_ps","ramp_ps","pulse_window_ps","outcome","sampled_jump_brackets_ps")),flush=True)
                if frames:
                    np.savez_compressed(args.output.with_name(f"{args.output.stem}-{record['ramp_ps']:g}ps.npz"),
                        s=frames,rows=record["rows"])
                report["runs"].append(record)
                args.output.write_text(json.dumps(report,separators=(",",":"),allow_nan=False)+"\n")


if __name__=="__main__":
    main()
