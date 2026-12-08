"""Verify exposure horizon cannot alter the same-seeded early trajectory."""
from pathlib import Path
import tempfile
from thermal_gate import build,relaxed,summarize
from src.atomistic import TriangularLattice
from run import CADENCE,HORIZON,key
from analyze import interval, event
if __name__=='__main__':
    assert interval(0,40)[0]==0 and interval(40,40)[1]==1
    assert event({'time_ps':18.000000000000004,'observed':True},18)
    assert not event({'time_ps':18.,'observed':False},18)
    n=48;field=7.;temperature=20.
    lattice=TriangularLattice(n,n,True)
    a,_=relaxed(n,field)
    with tempfile.TemporaryDirectory() as d:
        engine=Path(d)/'heun'
        build(engine)
        rng=key(6,0)
        r1=summarize(engine,a,lattice,field,temperature,.002,20.,CADENCE,rng)
        r2=summarize(engine,a,lattice,field,temperature,.002,HORIZON,CADENCE,rng)
        assert r1['Q']==r2['Q'][:len(r1['Q'])]
        assert r1['observed']==event(r2,18.)
        print('same-seeded 20 ps prefix matches 38 ps winding trace; early event label identical')
