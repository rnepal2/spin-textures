"""Deterministic final high-resolution stationarity check on the doubled square."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from extend import AffineCell,normalize,upsample
D=Path(__file__).parent; path=D/'runs'/'square_x2_fine.json'
x=json.loads(path.read_text())
s=np.load(D/'runs'/'square_x2_fine-n97.npz')['s'];n=len(s);c=AffineCell(n,'SC','rashba',2)
print('Initial',x['rows'][-1]['max_tangent'],flush=True)
def fg(z):
    f,g=c.objective(z,1.5,1.4)
    return f*n*n,g*n*n
fit=minimize(fg,s.ravel(),jac=True,method='L-BFGS-B',
    options=dict(ftol=5e-16,gtol=1e-9,maxiter=1200,maxcor=20,maxls=50))
s=normalize(fit.x.reshape(s.shape))[0]; r=c.report(s.ravel(),1.5,1.4)
hi=AffineCell(2*n+1,'SC','rashba',2);r.update(n=n,
   offgrid_energy=hi.evaluate(upsample(s,2*n+1),1.5,1.4,False)[0],optimizer_success=bool(fit.success),
   message=str(fit.message),iterations=int(fit.nit))
x.update(rows=[x['rows'][0],r],polished=True)
(D/'runs'/'square_x2_polished.json').write_text(json.dumps(x,indent=2,allow_nan=False))
np.savez_compressed(D/'runs'/'square_x2_polished.npz',s=s)
print('Final',r['energy'],r['offgrid_energy'],r['max_tangent'],r['message'],flush=True)
