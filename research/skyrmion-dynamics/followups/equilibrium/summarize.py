"""Collect numerical witnesses and identify packing from reciprocal vectors."""
from pathlib import Path
import json
import numpy as np
D=Path(__file__).parent

def tag(row):
    p=row['peaks']
    if len(p)<3: return ('unresolved',None)
    k1,k2=np.array(p[0]['k_lab']),np.array(p[1]['k_lab'])
    ang=np.degrees(np.arccos(np.clip(np.dot(k1,k2)/np.linalg.norm(k1)/np.linalg.norm(k2),-1,1)))
    lengths=np.linalg.norm(k1)/np.linalg.norm(k2)
    square=(p[1]['power_rel']>.97 and p[2]['power_rel']<.15 and abs(ang-90)<3 and abs(lengths-1)<.03)
    return ('square-like' if square else 'other',float(ang))

def main():
    out={}
    for p in sorted((D/'runs').glob('*.json')):
        x=json.loads(p.read_text());r=x['rows'][-1]
        gate=x.get('accepted')
        if gate is None and 'offgrid_energy' in r and len(x['rows'])>=2:
            gate=bool(r['optimizer_success'] and r['max_tangent']<3e-6 and r['tail']<1e-5
                      and abs(r['energy']-r['offgrid_energy'])<1e-6
                      and abs(r['energy']-x['rows'][-2]['energy'])<1e-6
                      and r['max_adjacent_angle_rad']<.9 and min(r['singular_values'])>.15
                      and max(r['singular_values'])<4 and r['affine_residual']<1e-9
                      and abs(r['physical_charge']-2)<1e-5)
        out[p.stem]=dict(seed=x['kind'],field=x['h'],n=r['n'],energy=r['energy'],tail=r['tail'],
            tangent_residual=r['max_tangent'],accepted=gate,charge=r['physical_charge'],
            packing=tag(r)[0],top_reciprocal_angle=tag(r)[1],offgrid_energy=r.get('offgrid_energy'))
    for p in D.glob('dealias*.json'):
        x=json.loads(p.read_text()); out[p.stem]=dict(seed=x['kind'],field=1.4,energy=x['energy'],charge=x['physical_charge'],
            packing=tag(x)[0],top_reciprocal_angle=tag(x)[1],offgrid_energy=x['other_quad_energy'],
            tangent_residual=x['other_quad_tangent'],accepted=False)
    (D/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    for k,x in out.items():
        print(f"{k:31} {x['energy']:+.12f}   {x['packing']:13}  {x['top_reciprocal_angle']:7.2f}°  Q={x.get('charge'):.0f} accepted={x['accepted']}")
if __name__=='__main__':main()
