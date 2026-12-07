"""Extract compact but independently auditable endpoints and plot summaries."""
import argparse
import json
from pathlib import Path

import numpy as np


def convert(path):
    data = json.loads(path.read_text())
    cadence=data["cadence_ps"]
    width=data["period_nm"]
    out = {k:v for k,v in data.items() if k!="dose"}
    entries = []
    for key, val in data["dose"].items():
        amplitude=float(key)
        drifts=[]
        for group in val["cohorts"]:
            cs=group["triplets"]
            n=len(cs)
            reference_times={len(q["trace"]) for p in cs for q in p["runs"]}
            assert len(reference_times)==1
            summaries=[]
            path_pairs=[]
            for seed in cs:
                pairs=seed["runs"]
                assert len(pairs)==3
                traces=[np.array(p["trace"],dtype=float) for p in pairs]
                end = [None if not np.isfinite(t[-1,1:]).all() else t[-1,1:].tolist() for t in traces]
                path_pairs.append(traces)
                summaries.append([seed["seed"],end,[p["observed"] for p in pairs],
                                  [p.get("loss_bracket_ps") for p in pairs],
                                  [round(float(np.max(np.abs(t[:,0]+1))),7) for t in traces]])
            tracks=np.array(path_pairs)
            paired=tracks[:,2,:,1:] / 2 - tracks[:,0,:,1:] / 2
            n_min = np.min(np.sum(np.isfinite(paired[:,:,1]),axis=0))
            if n_min == n:
                time_trace = [
                    [i*cadence,*np.mean(paired[:,i],axis=0).round(5).tolist()]
                    for i in range(paired.shape[1])
                ]
            else:
                time_trace=None
            drift_est=group["summary"]["drift"].get("odd_gradient")
            if time_trace is not None:
                assert np.allclose(time_trace[-1][1:],drift_est["mean_nm"],atol=1e-5)
            drifts.append(dict(dt_ps=group["dt_ps"],summary=group["summary"],
                               mean_odd_xy=time_trace,seed_endpoints=summaries))
        entries.append(dict(amplitude_K=amplitude,
                            initial_slope_K_per_nm=2*np.pi*amplitude/width,cohorts=drifts,
                            coarse_fine=val.get("comparison")))
    out["dose"]=sorted(entries,key=lambda e:e["amplitude_K"])
    out["endpoint_schema"]=["seed","end_xy_nm[-,uniform,+]","observed_loss","onset_brackets_ps","max_abs_Q_plus_1"]
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("inputs",type=Path,nargs="+")
    a=p.parse_args()
    a.out.write_text(json.dumps(dict(cases=[convert(i) for i in a.inputs]),
                                 separators=(",",":"),allow_nan=False)+"\n")
