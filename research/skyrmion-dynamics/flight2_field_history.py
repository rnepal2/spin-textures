"""Low-field controls: identical peak and peak dwell, different rise histories."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import tempfile

from flight_field_gate import initialize, library, run


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("checkpoint",type=Path)
    a=p.parse_args()
    data=[json.loads(s) for s in a.checkpoint.read_text().splitlines()] if a.checkpoint.exists() else []
    keys={(d["size"],d["dt_ps"],d["ramp_ps"]) for d in data}
    with tempfile.TemporaryDirectory() as tmp, a.checkpoint.open("a",buffering=1) as stream:
        lib=library(Path(tmp)/"history.so")
        for n,dt,ramps in ((48,.002,(0.,.25,.5,.62,.74,.88,1.,2.,4.,8.)),(64,.001,(0.,.5,.74,1.,2.,4.))):
            if not any((n,dt,r) not in keys for r in ramps):
                continue
            L,s=initialize(n)
            digest=hashlib.sha256(s.tobytes()).hexdigest()
            for ramp in ramps:
                if (n,dt,ramp) in keys:
                    continue
                d,_=run(lib,L,s,dt,ramp,4.+ramp,6.5,recovery=15.,cadence=.05)
                d.pop("rows")
                d["peak_dwell_ps"]=4.
                d["initial_sha256"]=digest
                print(n,dt,ramp,d["outcome"],d["sampled_jump_brackets_ps"],flush=True)
                stream.write(json.dumps(d,separators=(",",":"))+"\n")
if __name__=="__main__":
    main()
