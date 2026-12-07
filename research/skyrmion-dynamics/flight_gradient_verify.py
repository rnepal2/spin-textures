"""Independently reconstruct dose-response numbers from compact per-seed endpoints."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import linregress, t


def audit(record):
    previous_seeds = set()
    headline = []
    for case in record["cases"]:
        width = case["period_nm"]
        dose_by_seed = {}
        controls = {}
        every_coarse_key = set()
        for dose in case["dose"]:
            a = dose["amplitude_K"]
            g = 2*np.pi*a / width
            assert abs(g - dose["initial_slope_K_per_nm"]) < 1e-10
            held = {}
            for k in dose["cohorts"]:
                dt = k["dt_ps"]
                assert dt in (.001,.002)
                y = {}
                coarse = dt == .002
                for seed,end,loss,bracket,dev in k["seed_endpoints"]:
                    assert len(end) == len(loss) == len(bracket) == len(dev) == 3
                    assert all(bool(l) == (b is not None) for l,b in zip(loss,bracket))
                    assert seed not in y
                    y[seed] = end
                    ikey = (seed,dt)
                    if ikey not in controls:
                        controls[ikey] = (end[1],loss[1],bracket[1],dev[1])
                    else:
                        assert controls[ikey] == (end[1],loss[1],bracket[1],dev[1])
                    if coarse:
                        every_coarse_key.add(seed)
                        if all(v is not None for v in end):
                            dose_by_seed.setdefault(seed,[]).append((g,(np.array(end[2])-end[0])/2))
                observed = np.array([row[2] for row in k["seed_endpoints"]]).sum(axis=0)
                assert observed.tolist() == [f["count"] for f in k["summary"]["losses"]]
                pairs=np.array([(np.array(e[2])-e[0])/2 for e in y.values()
                                if all(z is not None for z in e)])
                assert len(pairs)==k["summary"]["complete_seed_triplets"]
                if len(pairs)>1:
                    target=k["summary"]["drift"]["odd_gradient"]
                    mu=pairs.mean(axis=0)
                    half=t.ppf(.975,len(pairs)-1)*pairs.std(axis=0,ddof=1)/np.sqrt(len(pairs))
                    np.testing.assert_allclose(mu,target["mean_nm"],atol=2e-6)
                    np.testing.assert_allclose(np.stack([mu-half,mu+half],axis=-1),
                                               target["ci95_nm"],atol=2e-6)
                    headline.append((case["size"],g,dt,len(pairs),int(np.sum(pairs[:,1]>0))))
                held[dt]=y
            if .001 in held:
                fine,coarse=held[.001],held[.002]
                assert fine.keys() <= coarse.keys()
                try:
                    worst=max(abs(v-w) for key in fine for f,c in zip(fine[key],coarse[key])
                              if f is not None and c is not None for v,w in zip(f,c))
                except ValueError:
                    worst=None
                stored=dose["coarse_fine"]["max_matched_endpoint_coordinate_difference_nm"]
                if stored is None:
                    assert worst is None
                else:
                    assert abs(stored-worst)<2e-6
        assert not every_coarse_key & previous_seeds
        previous_seeds |= every_coarse_key
        if (check := case.get("paired_dose_slope_nm_per_K_per_nm")) is not None:
            slopes=[]
            for records in dose_by_seed.values():
                if len(records)==len(case["dose"]):
                    g,v=zip(*records)
                    p=np.array(v)
                    slopes.append([linregress(g,p[:,i]).slope for i in range(2)])
            assert len(slopes)==check["n"]
            np.testing.assert_allclose(np.mean(slopes,axis=0),check["mean_nm"],atol=2e-6)
    return headline


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data",type=Path)
    args=parser.parse_args()
    for n,g,dt,retained,sign in audit(json.loads(args.data.read_text())):
        print(f"{n}² {g:.4f} K/nm {dt*1000:g} fs: {sign}/{retained} complete pairs drift toward +y")
