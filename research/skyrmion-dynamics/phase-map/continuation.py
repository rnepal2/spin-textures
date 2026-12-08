"""Carry the square and triangular branches through nearby parameter cuts."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from scan import two

HERE=Path(__file__).resolve().parent

def branch(task):
    kind,a,hs=task
    family={'SC':'square','SkX':'triangular'}[kind]
    name=HERE/'continuation'/f'{kind}_a{a:.4f}_h{hs[0]:.4f}_{hs[-1]:.4f}.jsonl'
    name.parent.mkdir(exist_ok=True)
    if name.exists(): return
    warm=None
    a0=.8 if kind=='SkX' else 1.5
    h0=1.17 if kind=='SkX' else 1.4
    bias=-.55 if kind=='SkX' else -1.35
    # Walk in anisotropy first to avoid reinitializing into a competing basin.
    for av in np.linspace(a0,a,max(1,int(np.ceil(abs(a-a0)/.085)))+1):
        p,z=two(float(av),h0,kind,29,950,bias,old=warm)
        if abs(p['q'])>.5 and p['quad_delta']<2e-6 and min(p['sv'])>.16: warm=z
    rows=[]
    for h in hs:
        p,z=two(a,h,kind,29,1100,bias,old=warm)
        q,v=two(a,h,kind,37,1550,bias,old=z if p['quad_delta']<3e-5 else warm)
        q.update(a=a,h=h,source='continuation',grid_delta=abs(q['f']-p['f']),
                 accepted=bool(q['family'] in ('square','triangular','other') and q['quad_delta']<2e-7 and q['tangent']<3e-4
                                and abs(q['q'])>.5 and min(q['sv'])>.16 and abs(q['f']-p['f'])<2e-5))
        rows.append(q)
        # Continue the target phase only. Record changed families but don't seed
        # from them or from numerically ill-conditioned high-h states.
        if abs(q['q'])>.5 and q['quad_delta']<2e-6 and q['family']==family: warm=v
        print(kind,a,h,q['family'],q['f'],q['accepted'],flush=True)
    tmp=name.with_suffix('.tmp')
    tmp.write_text(''.join(json.dumps(q,allow_nan=False)+'\n' for q in rows));tmp.replace(name)

if __name__=='__main__':
    cases=[('SC',1.5,[1.35,1.45,1.5,1.55,1.6,1.65,1.7,1.75,1.8,1.85,1.9]),
           ('SC',1.35,[1.15,1.25,1.35,1.45,1.5,1.55,1.6,1.65,1.7,1.75,1.8,1.85,1.9,1.95,2.0]),
           ('SkX',1.35,[1.2,1.25,1.35,1.45,1.5,1.55,1.6,1.65,1.7,1.75,1.8,1.85,1.9,1.95,2.0]),
           ('SkX',1.5,[1.2,1.3,1.35,1.4,1.45,1.5,1.55,1.6,1.65,1.7,1.75,1.8,1.85,1.9,1.95]),
           ('SC',1.42,[1.15,1.25,1.35,1.45,1.55,1.65,1.75,1.85,1.95]),
           ('SkX',1.42,[1.15,1.25,1.35,1.45,1.55,1.65,1.75,1.85,1.95])]
    with ProcessPoolExecutor(3) as pool: list(pool.map(branch,cases))
