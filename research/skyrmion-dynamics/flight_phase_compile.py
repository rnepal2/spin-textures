"""Combine per-seed affine runs and previous fixed-cell references."""
import argparse,json
from pathlib import Path
from phase_reference import cone_x, tensor, uniform, cycloid
import numpy as np

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("out",type=Path)
p.add_argument("runs",type=Path,nargs="+")
o=p.parse_args()
root=Path(__file__).resolve().parent
ref=json.loads((root/"results/phase-reproduction.json").read_text())
orient=json.loads((root/"results/phase-mixed-orientation.json").read_text())
records=[json.loads(f.read_text()) for f in o.runs]
for r in records:
    r.pop("spiral_x", None)
    T=tensor(r["model"])
    axis=1 if r["model"]=="tilted_atan_0p1" else 0
    r["coplanar_spiral_witness"]=cycloid(r["a"],r["h"],np.linalg.norm(T[:,axis])).energy
refs=ref["native_grid_additional_seed_diagnostics"]["mixed_structure"]
sc=next(r for r in refs if r["a"]==.6 and r["h"]==1.3 and r["seed"]=="SC")
best=min(orient["results"],key=lambda r:r["SkX"]["energy"])
if not all(r["accepted"] for r in records if r["model"]=="mixed_5_to_1" and r["repeats_x"]==1):
    raise ValueError("Expected two converged primitive starts for each candidate.")
arch=dict(schema=1, references=dict(rectangular_square_0deg=sc,
        best_rectangular_skx_energy=best["SkX"]["energy"],best_rectangular_skx_orientation=best["angle_degrees"]),
        tilted_figure_10_cone_witness=cone_x(1.3,1.5,tensor("tilted_atan_0p1")[:,0]), runs=records)
o.out.write_text(json.dumps(arch,separators=(",",":"),allow_nan=False)+"\n")
