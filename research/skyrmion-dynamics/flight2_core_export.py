"""Compact, reconstructable summary of local-charge and full-strip comparisons."""
from argparse import ArgumentParser
import json
from pathlib import Path
import numpy as np


def compact(rec):
    tr = rec['trace']
    times=np.array([r['t_ps'] for r in tr])
    q=np.array([r['Q'] for r in tr])
    flux=np.array([r['flux'] for r in tr])
    edge=[r.get('Q_edge_2_rows') for r in tr]
    disk=np.array([r['Q_initial_disk'] for r in tr])
    loc=[r['core'] for r in tr]
    sizes=np.array([0 if x is None else x['sites'] for x in loc])
    records=[]
    for i,r in enumerate(tr[1:],1):
        if not (r['events'] or r['alt_events']): continue
        records.append(dict(bracket_ps=[float(times[i-1]),float(times[i])],primary=r['events'],
                            alternate=r['alt_events'],Q_before_after=q[i-1:i+1].tolist(),
                            disk_before_after=disk[i-1:i+1].tolist(),
                            core_before_after=loc[i-1:i+1],
                            outward_charge_step=float(flux[i]-flux[i-1])))
    def bounds(x):
        return [float(min(x)),float(max(x))]
    result=dict(npz=rec['npz'], source_sha256=rec['sha256'], boundary='periodic' if rec['wrap_y'] else 'open strip',
                cadence_ps=float(times[1]-times[0]), horizon_ps=float(times[-1]),
                Q_range=bounds(q), edge_region_Q_range=bounds(edge) if edge[0] is not None else None,
                initial_disk_Q_1p5nm_range=bounds(disk[:,1]),
                initial_disk_Q_1p5nm_recovery_final_4ps_range=bounds(disk[(times>=times[-1]-4-1e-10),1]),
                largest_cluster_sites_range=[int(sizes.min()),int(sizes.max())],
                final_core=loc[-1], final_global_Q=float(q[-1]), final_outward_charge=float(flux[-1]),
                alt_final_outward_charge=tr[-1]['alt_flux'], end_global_balance=tr[-1]['balance'],
                max_prism_integer_error=rec['max_prism_integer_error'],events=records)
    return result


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path); p.add_argument('inputs',nargs='+',type=Path)
    a=p.parse_args()
    records=[compact(json.loads(f.read_text())) for f in sorted(a.inputs)]
    obj=dict(schema='spin-textures-flight2-core-audit/v1', frame_storage='float32 spins renormalized to float64',
             core='largest connected component with m_z<0 (not a tracked identity)', local_Q_radii_nm=[1,1.5,2],
             event_columns=['triangle_primitive_i','triangle_primitive_j','distance_to_open_edge_nm','signed_prism_degree'],
             cases=records)
    a.out.write_text(json.dumps(obj,allow_nan=False,separators=(',',':'))+'\n')

if __name__=='__main__': main()
