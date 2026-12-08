"""Fill the 1-D and uniform comparators at continuation-only sample points."""
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scan import one,OUT

def evaluate(v):
    a,h=v
    p=OUT/f'a{a:+.5f}_h{h:.5f}.profile.json'
    earlier=list(OUT.glob(f'a{a:+.5f}_h{h:.5f}*.json'))
    if earlier: return
    u,sp=one(a,h)
    t=p.with_suffix('.tmp')
    t.write_text(json.dumps(dict(a=a,h=h,uniform=u,one=sp,two=[]),allow_nan=False)+'\n')
    t.replace(p)

if __name__=='__main__':
    hs=[1.15,1.2,1.25,1.3,1.35,1.4,1.45,1.5,1.55,1.6,1.65,1.7,1.75,1.8,1.85,1.9,1.95,2.]
    with ProcessPoolExecutor(3) as ex:
        list(ex.map(evaluate, [(a,h) for a in (1.35,1.42,1.5) for h in hs]))
