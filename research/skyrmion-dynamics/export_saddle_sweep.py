"""Export validated matched-field barrier values, preserving the crossover bracket."""
import argparse
import json
from pathlib import Path


def data(paths):
    cases = {}
    shape = None
    for path in paths:
        obj = json.loads(path.read_text())
        new_shape = obj["nx"], obj["ny"]
        if shape is None:
            shape = new_shape
        elif shape != new_shape:
            raise ValueError("Do not mix strip sizes in a single line.")
        for row in obj["cases"]:
            field = row["B_T"]
            barriers = [row[route]["barrier_meV"] for route in ("bulk", "edge")]
            assert all(v > 0 for v in barriers)
            if field in cases and max(abs(a-b) for a,b in zip(cases[field],barriers)) > 3e-4:
                raise ValueError(f"Inconsistent saddle energies at {field:g} T")
            cases[field] = barriers
    rows = sorted(cases.items())
    cross = [(f0, f1) for (f0,(b0,e0)), (f1,(b1,e1)) in zip(rows,rows[1:])
             if b0 > e0 and b1 < e1]
    if len(cross) != 1:
        raise ValueError("Expected exactly one sampled barrier-ordering reversal.")
    return dict(nx=shape[0],ny=shape[1],bracket_T=cross[0],
                rows=[[f, round(b,4), round(e,4)] for f,(b,e) in rows])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("inputs",type=Path,nargs="+")
    a=p.parse_args()
    a.output.write_text(json.dumps(data(a.inputs),indent=2)+"\n")
