"""Resolution and bidirectional seed replay of the closest packing contests."""
from pathlib import Path
import json
from concurrent.futures import ProcessPoolExecutor
from scan import two,one,OUT

CASES=[(1.42,h) for h in [1.17,1.19,1.20,1.21,1.23,1.24,1.25]]+[(1.5,h) for h in [1.55,1.575,1.60,1.625,1.65,1.7,1.75,1.85,1.9]]
def check(case):
    a,h,kind=case
    path=Path(__file__).parent/'continuation'/f'cross-{kind}-{a:.3f}-{h:.4f}.jsonl'
    if path.exists():return
    bias=-.55 if kind=='SkX' else -1.35
    _,z=two(a,h,kind,29,1050,bias)
    p,z=two(a,h,kind,41,1800,bias,old=z)
    q,z=two(a,h,kind,51,2300,bias,old=z)
    q.update(a=a,h=h,source="high-resolution replay",grid_delta=abs(q['f']-p['f']),
       accepted=bool(q['family'] in ('square','triangular','other') and q['quad_delta']<2e-7 and q['tangent']<3e-4 and abs(q['q'])>.5 and min(q['sv'])>.16 and abs(q['f']-p['f'])<2e-5))
    path.write_text(json.dumps(q)+'\n')
    print(a,h,kind,q['family'],q['f'],q['tangent'],q['accepted'],flush=True)
def compare(x):
    a,h=x
    p=OUT/f'a{a:+.5f}_h{h:.5f}.profile.json'
    if list(OUT.glob(f'a{a:+.5f}_h{h:.5f}*.json')): return
    u,sp=one(a,h)
    p.write_text(json.dumps(dict(a=a,h=h,uniform=u,one=sp,two=[]))+'\n')
if __name__=='__main__':
    with ProcessPoolExecutor(6) as e:
        list(e.map(compare,CASES))
        list(e.map(check,[(a,h,k) for a,h in CASES for k in ['SC','SkX']]))
