"""Independently replay the midpoint counts and check preregistered provenance."""
import argparse
import hashlib
import json
import math
from pathlib import Path

from flight2_heat_audit import endpoint
from flight2_heat_refine import MIDPOINT


def audit(primary, refinement, preview):
    full=json.loads(primary.read_text())
    offgrid=json.loads(refinement.read_text())
    source=preview.read_bytes()
    assert json.loads(source)['primary_prefix']==4
    assert hashlib.sha256(source).hexdigest()==offgrid['design_preview_sha256']
    assert offgrid['engine']==full['engine']
    assert offgrid['complete_prefix']==24
    assert {(r['field_T'],r['temperature_K']) for r in offgrid['cohorts']}==set(MIDPOINT)
    all_seeds={r['seed'] for c in full['cohorts'] for r in c['runs']}
    for c in offgrid['cohorts']:
        assert c['n']==len(c['runs'])==24
        count=0
        for r in c['runs']:
            assert r['seed'] not in all_seeds
            all_seeds.add(r['seed'])
            below=set(r['samples_below_half_charge'])
            i=next((i for i in range(1,46) if all(j in below for j in range(i,i+6))),None)
            assert r['observed']==(i is not None)
            assert math.isclose(r['time_ps'],i*.4 if i is not None else 18)
            count+=int(i is not None)
        assert c['events']==count
        assert all(math.isclose(x,y) for x,y in zip(c['event_fraction_ci95'],endpoint(count,c['n'])))
        yield (c['field_T'],c['temperature_K'],count,c['n'],*c['event_fraction_ci95'])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('primary',type=Path)
    p.add_argument('refinement',type=Path)
    p.add_argument('preview',type=Path)
    a=p.parse_args()
    for b,t,d,n,lo,hi in audit(a.primary,a.refinement,a.preview):
        print(f'| {b:g} T | {t:g} K | {d}/{n} | {lo:.1%}–{hi:.1%} |')
