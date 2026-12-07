"""Check whether near-zero initial modes resemble translations, not collapse."""
import argparse
import json
from pathlib import Path

import numpy as np

from flight2_heat_run import FIELDS
from field_gate import tangent, tangent_modes
from thermal_gate import relaxed
from src.atomistic import TriangularLattice

def main(output):
    report={}
    for n, field in [(48,b) for b in FIELDS] + [(64,6.),(64,7.)]:
        a,info=relaxed(n,field)
        lattice=TriangularLattice(n,n,True)
        w,modes=tangent_modes(lattice,a,field,k=4)
        deriv=[]
        for axis in (0,1):
            diff=(np.roll(a,1,axis)-np.roll(a,-1,axis))/2
            deriv.append(tangent(a,diff).ravel())
        span,_=np.linalg.qr(np.array(deriv).T,mode='reduced')
        overlap2=np.linalg.norm(span.T@modes.reshape(-1,4),axis=0)**2
        if np.any(overlap2<0) or np.any(overlap2>1+1e-12):
            raise ValueError(overlap2)
        record=dict(initial_sha256=info['initial_sha256'],eigenvalues_meV=w.tolist(),
                    overlap2_with_translation_subspace=overlap2.tolist())
        print(n,field,record,flush=True)
        report[f'{n}:{field:g}']=record
    output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    a=p.parse_args()
    main(a.output)
