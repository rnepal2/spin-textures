"""Save authentic matched spin snapshots through and after an abrupt pulse."""
import argparse
import json
from pathlib import Path
import tempfile

import numpy as np

from field_film import triangle_geometry
from flight_field_gate import initialize, library, run

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    p.add_argument("cases",nargs="+",type=float,metavar="T_OR_PS",help="alternating peak T and duration ps")
    p.add_argument("--size",type=int,default=64)
    p.add_argument("--dt-fs",type=float,default=1)
    a=p.parse_args()
    if len(a.cases)%2:
        p.error("supply peak T and width ps pairs")
    n=a.size
    L,s=initialize(n)
    a.output.mkdir(exist_ok=True,parents=True)
    audit=[]
    with tempfile.TemporaryDirectory() as tmp:
        lib=library(Path(tmp)/"pulse-map.so")
        for i,(b,w) in enumerate(zip(a.cases[::2],a.cases[1::2])):
            row,x=run(lib,L,s,a.dt_fs/1000,0,w,top=b,recovery=12.,cadence=.025,snap=True)
            records=np.asarray(row["rows"])
            events=[]
            for j in np.flatnonzero(abs(np.diff(records[:,2]))>.5):
                u0,v0=triangle_geometry(x[j],L.triangles)
                u1,v1=triangle_geometry(x[j+1],L.triangles)
                idx=np.flatnonzero((v0<0)&(v1<0)&(u0*u1<0))
                assert len(idx)==1,(b,w,records[j,0],idx)
                k=idx.item()
                events.append(dict(time_ps=records[j:j+2,0].tolist(),triangle_ji=np.column_stack(np.divmod(L.triangles[k],n)).tolist(),
                                   determinants=[float(u0[k]),float(u1[k])],denominators=[float(v0[k]),float(v1[k])]))
            audit.append({k:v for k,v in row.items() if k!="rows"}|{"branch_events":events})
            print(b,w,row["outcome"],events)
            np.savez_compressed(a.output/f"snapshot-{i+1}.npz",rows=row["rows"],s=x,peak=b,width=w)
    (a.output/"snapshot-diagnostics.json").write_text(json.dumps({"cases":audit},indent=2)+"\n")

if __name__=="__main__":
    main()
