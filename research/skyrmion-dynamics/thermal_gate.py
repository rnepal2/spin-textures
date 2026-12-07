"""Build the seeded Heun engine and run a bounded thermal-survival experiment."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from spirit import hamiltonian, simulation, state, system, version

from field_gate import MAT, REVISION, ROT, configure, seed, tangent, lowest_mode
from src.atomistic import TriangularLattice

HERE = Path(__file__).resolve().parent
KB = .08617333


def build(dest):
    source = HERE / "thermal_heun.cpp"
    command = [os.environ.get("CXX", "c++"), "-O3", "-std=c++17", "-Wall", "-Wextra",
               "-Werror", str(source), "-o", str(dest)]
    subprocess.run(command, check=True)
    return {"source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            "compiler": subprocess.check_output([command[0], "--version"], text=True).splitlines()[0]}


def evolve(engine, a, *, field, temperature, dt, horizon, cadence, rng_seed, noise_substeps=1,
           periodic=True, material=MAT, damping=.1, mode="spins"):
    if material.moment_bohr != 3:
        raise ValueError("thermal engine is pinned to the reference 3 mu_B moment")
    ny, nx = a.shape[:2]
    steps, sample = round(horizon / dt), round(cadence / dt)
    if not (sample and math.isclose(steps * dt, horizon) and math.isclose(sample * dt, cadence)):
        raise ValueError("horizon and cadence must be integer multiples of timestep")
    with tempfile.TemporaryDirectory(prefix="spin-thermal-") as tmp:
        src, out = Path(tmp)/"initial.bin", Path(tmp)/"trace.bin"
        np.asarray(a, dtype="<f8").tofile(src)
        argv = [engine, nx, ny, int(periodic), field, temperature, dt, steps, sample, rng_seed,
                noise_substeps, material.exchange_mev, material.dmi_mev, material.anisotropy_mev,
                damping, src, out, mode]
        subprocess.run(list(map(str, argv)), check=True)
        v = np.fromfile(out, dtype="<f8")
    if mode == "field":
        return v.reshape(a.shape)
    count = steps//sample+1
    return v.reshape(count) if mode == "single_z" else v.reshape(count, ny, nx, 3)


def relaxed(n, field):
    if version.revision != REVISION:
        raise ValueError(f"expected Spirit revision {REVISION}")
    with state.State(quiet=True) as p:
        configure(p, n, n, True, MAT, 4)
        direction = system.get_spin_directions(p)
        start = seed(n, 1/3)
        # Follow field from a relaxed 4 T texture rather than quenching into the test field.
        fields = list(np.arange(4., field, .5)) + [field]
        for b in fields:
            hamiltonian.set_field(p, b, [0, 0, 1])
            direction[:] = start.reshape(-1, 3) @ ROT.T
            simulation.start(p, simulation.METHOD_LLG, simulation.SOLVER_LBFGS_OSO,
                             n_iterations=6000, n_iterations_log=6000)
            start = (direction @ ROT).reshape(n, n, 3)
    L = TriangularLattice(n, n, True)
    e,g = L.energy_gradient(start,MAT,field)
    residual = float(np.linalg.norm(tangent(start,g),axis=-1).max())
    q = L.charge(start)
    if residual > 2e-6 or abs(q+1) > 1e-8:
        raise ValueError((field,residual,q))
    return start, {"max_tangent_meV": residual, "Q": q, "energy_meV": e.total_mev,
                   "lowest_tangent_meV": lowest_mode(L,start,field)["lowest_tangent_eigenvalue_meV"],
                   "initial_sha256": hashlib.sha256(start.astype("<f8").tobytes()).hexdigest()}


def loss(q, cadence, persistence_ps=2):
    """First *confirmed* absence of |Q| >= 0.5; retain bracket and right censor."""
    span = round(persistence_ps/cadence)
    if span < 1 or len(q) <= span or not math.isclose(span*cadence, persistence_ps):
        raise ValueError("invalid persistence period")
    candidates = [i for i in range(1,len(q)-span)
                  if all(abs(v)<.5 for v in q[i:i+span+1])]
    if candidates:
        i = candidates[0]
        return {"observed":True, "time_ps":i*cadence,
                "loss_bracket_ps":[(i-1)*cadence,i*cadence],
                "confirmed_at_ps":(i+span)*cadence}
    return {"observed":False, "time_ps":(len(q)-1-span)*cadence}


def survival(rows):
    """Kaplan-Meier with log-log Greenwood intervals; endpoint cases left undefined."""
    s, greenwood = 1., 0.
    curve = []
    for t in sorted({r["time_ps"] for r in rows}):
        n = sum(r["time_ps"] >= t for r in rows)
        d = sum(r["time_ps"] == t and r["observed"] for r in rows)
        c = sum(r["time_ps"] == t and not r["observed"] for r in rows)
        s *= 1-d/n
        if 0 < d < n:
            greenwood += d/(n*(n-d))
        ci = None
        if 0 < s < 1:
            err = 1.95996398454*math.sqrt(greenwood)/abs(math.log(s))
            mu = math.log(-math.log(s))
            ci = [math.exp(-math.exp(mu+err)), math.exp(-math.exp(mu-err))]
        curve.append(dict(time_ps=t,risk=n,events=d,censored=c,survival=s,ci95=ci))
    return curve


def endpoint_interval(events,n):
    """Clopper-Pearson, all runs have the same observation horizon."""
    from scipy.stats import beta
    return [float(beta.ppf(.025,events,n-events+1)) if events else 0.,
            float(beta.ppf(.975,events+1,n-events)) if events<n else 1.]


def summarize(engine, a, lattice, field, temp, dt, horizon, cadence, key):
    out=evolve(engine,a,field=field,temperature=temp,dt=dt,horizon=horizon,cadence=cadence,
               rng_seed=key,noise_substeps=2 if dt==.002 else 1)
    q = [lattice.charge(v) for v in out]
    error = float(np.max(np.abs(np.linalg.norm(out,axis=-1)-1)))
    if not math.isfinite(error) or error > 1e-12:
        raise AssertionError(error)
    return dict(loss(q,cadence), seed=key,max_unit_norm_error=error,
                Q=[round(x,7) for x in q])


def pilot(engine, metadata, jobs, count, duration, fields, temperatures, size, steps, seed_base=109711):
    if count < 1 or jobs < 1 or duration <= 2 or len(set(steps)) != len(steps) or len(set(fields)) != len(fields) or len(set(temperatures)) != len(temperatures):
        raise ValueError("provide positive sample/worker counts, duration >2 ps and unique conditions")
    cadence=.4
    conditions=[]
    starts={}
    for f in fields:
        starts[f]=relaxed(size,f)
    L=TriangularLattice(size,size,True)
    pool=ThreadPoolExecutor(max_workers=jobs)
    with pool:
        work={}
        for f in fields:
            start,_=starts[f]
            for temp in temperatures:
                # Common random numbers *within* a dt comparison only.
                keys=[seed_base + 100000*(fields.index(f)*len(temperatures)+temperatures.index(temp))+j
                      for j in range(count)]
                for dt in steps:
                    work[f,temp,dt]=[pool.submit(summarize,engine,start,L,f,temp,dt,duration,cadence,k)
                                     for k in keys]
        for (f,t,dt), fs in work.items():
            rows=[x.result() for x in fs]
            d=sum(r["observed"] for r in rows)
            result=dict(field_T=f, temperature_K=t, dt_ps=dt,duration_ps=duration,
                        observation_window_ps=duration-2,cadence_ps=cadence,
                        event_fraction=d/count,event_fraction_ci95=endpoint_interval(d,count),
                        survival=survival(rows),trajectories=rows)
            print(f,t,dt,d,count,flush=True)
            conditions.append(result)
    return dict(engine=metadata,spirit_initialization_revision=REVISION,
                shape=[size,size],boundary="periodic",damping=.1,temperature_quench=True,
                event_definition="first sampled |Q| below 0.5 sustained for at least 2 ps",
                initial_states={str(f):v[1] for f,v in starts.items()},
                conditions=conditions)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("--workers",type=int,default=3)
    p.add_argument("--members",type=int,default=8)
    p.add_argument("--duration",type=float,default=20)
    p.add_argument("--fields",type=float,nargs="+",default=[4.,7.])
    p.add_argument("--temperatures",type=float,nargs="+",default=[20.,40.])
    p.add_argument("--size",type=int,default=48)
    p.add_argument("--seed-base",type=int,default=109711)
    p.add_argument("--steps",type=float,nargs="+",choices=[.002,.001],default=[.002,.001])
    args=p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        engine=Path(tmp)/"heun"
        m=build(engine)
        r=pilot(engine,m,args.workers,args.members,args.duration,args.fields,args.temperatures,
                args.size,args.steps,args.seed_base)
    args.out.write_text(json.dumps(r,separators=(",",":"),allow_nan=False)+"\n")
