"""Replay a finite-time atlas condition and apply the original-core witness audit.

The archived final labels (not a new classifier fit) are the basis of the figure.
A replay reports the audit independently, without silently relabeling the data.
"""
import numpy as np
from current_gate import setup
from stability_atlas_pilot import pulse
from thermal_gate import build
from src.atomistic import TriangularLattice
from .core_tracker import assess, Tube
from .field import OUT

def replay(field, torque, temperature, seed, cadence=.2):
    """Same 36 ps on/80 ps recovery at 4 T; 2 fs Heun with two noise substeps."""
    if cadence not in (.1,.2):
        raise ValueError("the audit supports 0.1 or 0.2 ps output cadence")
    L=TriangularLattice(48,48,(True,False))
    start,_,initial=setup(L)
    OUT.mkdir(parents=True,exist_ok=True)
    engine=OUT/'atlas-heun'
    if not engine.exists():
        build(engine)
    frames=pulse(engine,start,L,field,torque,temperature,seed,cadence=cadence)
    result=assess(frames,L,cadence)
    # As in core_run.py/fine60.py, independent interlaced coarser grids must
    # support a positive witness; abstention is not a physical phase.
    if result['outcome']:
        d0=Tube(L,1.65).evaluate(frames[::2],2*cadence)
        d1=Tube(L,1.65).evaluate(frames[1::2],2*cadence)
        result['coarsened']=[d0,d1]
        if (result['outcome'] not in {d0['label'],d1['label']}
                or any(d['label'] not in (None,result['outcome']) for d in (d0,d1))):
            result['outcome']=None
            result['cadence_conflict']=True
    return dict(case=[temperature,field,torque,seed],cadence_ps=cadence,
                dt_ps=.002,pulse_ps=36.,recovery_ps=80.,initial=initial,
                charge=[float(L.charge(s)) for s in frames],**result)
