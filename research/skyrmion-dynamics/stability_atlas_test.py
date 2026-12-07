"""Cross-check the joint pulse engine against the existing thermal and torque gates."""
from pathlib import Path
import tempfile
import numpy as np

from current_gate import Driver, load_kernel
from src.atomistic import TriangularLattice
from stability_atlas_pilot import classify, pulse
from thermal_gate import build, evolve


def check():
    rng=np.random.default_rng(33)
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)
        engine=path/"heun"
        build(engine)
        torque=load_kernel(path/"current.so")
        for py in (False,True):
            L=TriangularLattice(8,9,(True,py))
            a=rng.normal(size=(9,8,3))
            a/=np.linalg.norm(a,axis=-1,keepdims=True)
            legacy=evolve(engine,a,field=4,temperature=20,dt=.002,horizon=.8,
                          cadence=.4,rng_seed=311,noise_substeps=2,periodic=py)
            combined=pulse(engine,a,L,4,0,20,311,dt=.002,horizon=.8,pulse_end=.4)
            np.testing.assert_array_equal(combined,legacy)
            coarse=pulse(engine,a,L,7,.3,0,0,dt=.0002,horizon=.8,pulse_end=.4)
            fine=pulse(engine,a,L,7,.3,0,0,dt=.0001,horizon=.8,pulse_end=.4)
            ref=a.copy()
            errors=[]
            for i, bias, drive in ((1,7,.3),(2,4,0)):
                Driver(L,torque,bias=bias).advance(ref,drive,.0001,4000)
                ec=float(np.max(np.abs(coarse[i]-ref)))
                ef=float(np.max(np.abs(fine[i]-ref)))
                assert ef < .4*ec and ef < 1e-4, (py,i,ec,ef)
                errors.append((ec,ef))
            print(f"periodic_y={py}: thermal replay exact; combined-pulse RK4 errors {errors}")
def route_checks():
    for qloss, flux, balance, label in ((0,-1,0,"edge"),(0,0,1,"interior"),
                                       (0,-.5,.5,"unresolved-loss"),(-1,0,0,"retained")):
        trace = [[.4*k, -1 if k<20 else qloss, 0 if k<20 else flux,
                  0 if k<20 else balance, None, None, None] for k in range(75)]
        got = classify(trace)
        assert got["outcome"]==label, (label,got)
    print("Settled route audit distinguishes edge, interior, unresolved and retained.")
if __name__=="__main__":
    check()
    route_checks()
