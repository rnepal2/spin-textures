"""Check orientation sensitivity of the unresolved mixed-DMI example."""
import argparse
import json
from pathlib import Path

import numpy as np

from phase_reference import tensor
from phase_relaxation import Cell, upsample


def rotation(angle_degrees):
    angle = np.radians(angle_degrees)
    c,s = np.cos(angle),np.sin(angle)
    return np.array([[c,-s],[s,c]])


def relax_orientation(angle, grids=(25,37,49)):
    rows=[]
    for kind in ("SC","SkX"):
        for bias in (-.55,-1.35):
            spin=None
            for n in grids:
                cell=Cell(n,kind,"mixed_5_to_1")
                # The two columns of the DMI map transform under rotation of
                # the cell's spatial basis. Spin components remain in lab axes.
                cell.dmi=tensor("mixed_5_to_1") @ rotation(angle)
                initial=cell.seed(bias) if spin is None else upsample(spin,n)
                spin, out=cell.optimize(initial,.6,1.3,iterations=1700)
                out.update(kind=kind,bias=bias,n=n)
                rows.append(out)
    return dict(cell_angle_degrees=angle,rows=rows)


def summary(result):
    rows=result["rows"]
    grids=sorted({r["n"] for r in rows})
    if len(grids)<2 or len(rows)!=4*len(grids):
        raise ValueError("Need both seeds and families at each of at least two grids")
    outcomes={}
    for kind,charge in (("SC",1),("SkX",2)):
        levels=[[r for r in rows if r["kind"]==kind and r["n"]==n] for n in grids[-2:]]
        old,new = [min(r["energy"] for r in p) for p in levels]
        assert len(levels[0])==len(levels[1])==2
        assert max(r["energy"] for r in levels[1])-new < 1e-6
        assert abs(new-old)<1e-6
        assert all(r["optimizer_success"] and r["max_tangent"]<3e-6 and
                   r["tail_spectral_power_fraction"]<1e-5 and r["max_adjacent_angle_rad"]<.8 and
                   abs(r["charge"]-charge)<1e-5 and
                   all(abs(t["virial"])<1e-10 and .32<t["inverse_scale"]<3.
                       for t in r["terms"]) for r in levels[1])
        outcomes[kind]=dict(energy=new,last_grid_difference=abs(new-old),
                            max_tangent=max(r["max_tangent"] for r in levels[1]))
    return dict(angle_degrees=result["cell_angle_degrees"],**outcomes)


def compile_results(paths):
    data=[json.loads(p.read_text()) for p in paths]
    return dict(schema_version=1,model="mixed_5_to_1",a=.6,h=1.3,
                results=sorted((summary(x) for x in data),key=lambda x:x["angle_degrees"]),
                evidence=sorted(data,key=lambda x:x["cell_angle_degrees"]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    m=p.add_mutually_exclusive_group(required=True)
    m.add_argument("--angle",type=float)
    m.add_argument("--combine",type=Path,nargs="+")
    args=p.parse_args()
    record = relax_orientation(args.angle) if args.combine is None else compile_results(args.combine)
    args.out.write_text(json.dumps(record,separators=(",",":"),allow_nan=False)+"\n")
