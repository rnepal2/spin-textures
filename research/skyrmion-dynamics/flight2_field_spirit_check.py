"""Cross-check selected finite pulses using independent native Spirit SIB dynamics."""
import argparse
import json
from pathlib import Path

import numpy as np
from spirit import hamiltonian, simulation, state, system, version
from spirit.parameters import llg

from field_film import triangle_geometry
from field_gate import MAT, REVISION, ROT, configure
from flight_field_gate import initialize


def native_cases(n, cases, dt=.001, recovery=12.):
    assert version.revision==REVISION
    L,s=initialize(n)
    output=[]
    with state.State(quiet=True) as p:
        configure(p,n,n,True,MAT,4)
        native=system.get_spin_directions(p)
        llg.set_direct_minimization(p,False)
        llg.set_damping(p,.1)
        llg.set_temperature(p,0)
        llg.set_stt(p,False,0,[0,1,0])
        llg.set_convergence(p,0)
        llg.set_timestep(p,dt)
        for peak,width in cases:
            native[:]=s.reshape(-1,3)@ROT.T
            hamiltonian.set_field(p,peak,[0,0,1])
            marks=np.unique(np.round(np.r_[np.arange(0,width+recovery,.05),width,width+recovery],9))
            steps=np.rint(marks/dt).astype(int)
            assert np.max(abs(steps*dt-marks))<1e-8
            norms=0.
            last=None
            qlog=[]
            events=[]
            is_recovery=False
            for t,k,k0 in zip(marks,steps,np.r_[0,steps[:-1]]):
                if k>k0:
                    run=simulation.start(p,simulation.METHOD_LLG,simulation.SOLVER_SIB,
                                         n_iterations=int(k-k0),n_iterations_log=int(k-k0))
                    assert run.total_iterations==k-k0
                a = (native @ ROT).reshape(n,n,3)
                norm=float(np.max(abs(np.linalg.norm(a,axis=-1)-1)))
                norms=max(norms,norm)
                q=L.charge(a)
                u,v=triangle_geometry(a,L.triangles)
                if last is not None and abs(qlog[-1][1]-q)>.5:
                    t0,u0,v0=last
                    idx=np.flatnonzero((v0<0)&(v<0)&(u0*u<0))
                    assert len(idx)==1,(peak,width,t,idx)
                    i=idx.item()
                    events.append(dict(time_ps=[float(t0),float(t)],determinants=[float(u0[i]),float(u[i])],
                                       denominators=[float(v0[i]),float(v[i])],
                                       triangle_ji=np.column_stack(np.divmod(L.triangles[i],n)).tolist()))
                qlog.append((float(t),q,float(a[...,2].min())))
                last=(t,u,v)
                if t>=width and not is_recovery:
                    hamiltonian.set_field(p,4.,[0,0,1])
                    is_recovery=True
            assert norms<1e-8 and abs(qlog[0][1]+1.)<1e-8
            t_final,q_final,mz_final=qlog[-1]
            final="retained" if abs(q_final+1)<1e-8 else "lost" if abs(q_final)<1e-8 and mz_final>.99 else "unresolved"
            output.append(dict(peak_T=peak,width_ps=width,size=n,dt_ps=dt,recovery_ps=recovery,temperature_K=0,
                               final=final,t_final_ps=t_final,final_q=q_final,min_mz=mz_final,max_norm_error=norms,branch_events=events))
            print(peak,width,final,events,flush=True)
    return dict(engine="Spirit SIB",revision=REVISION,cases=output)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("case",nargs="+",type=float,help="alternating peak T and width ps")
    p.add_argument("--size",type=int,default=64)
    p.add_argument("--dt-fs",type=float,default=1.)
    a=p.parse_args()
    if len(a.case)%2!=0:
        p.error("need pairs of peak T and width ps")
    report=native_cases(a.size,list(zip(a.case[::2],a.case[1::2])),a.dt_fs/1000)
    a.output.write_text(json.dumps(report,indent=2)+"\n")
