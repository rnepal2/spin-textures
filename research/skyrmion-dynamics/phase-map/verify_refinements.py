"""Audit the reported crossings from the shipped high-resolution records."""
from pathlib import Path
import json
HERE=Path(__file__).parent
DATA=json.loads((HERE/'summary.json').read_text())
POINTS={(p['a'],p['h']):p for p in DATA['points']}
CHECKS=[(1.42,1.23,1.24),(1.5,1.575,1.6)]

def verify():
    for a,lo,hi in CHECKS:
        p,q=(POINTS[a,h] for h in (lo,hi))
        for row,stage in [(p,'square'),(q,'triangular')]:
            vals=row['energies']
            assert row['family']==stage
            assert row['unqualified_lower']==0
            assert vals[stage] == min(vals.values())
            assert abs(vals['square']-vals['triangular'])>3e-6
        assert any(b['a']==a and b['lo']==lo and b['hi']==hi for b in DATA['brackets'])
    for row in DATA['points']:
        if row['a']>=2 or row['h']>=max(2,2*row['a']+1):
            assert row['family']=='uniform'
    print('The signs, accepted labels and uniform-bound consistency were verified.')

if __name__=='__main__': verify()
