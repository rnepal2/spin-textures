"""Audit the stored finite-window run and Brownian-step pairing."""
import argparse
import json
from pathlib import Path

from thermal_gate import loss, survival, endpoint_interval


def test(d):
    for x in d["initial_states"].values():
        assert abs(x["Q"]+1)<1e-8 and x["max_tangent_meV"]<2e-6
        assert x["lowest_tangent_meV"]>0
    cadence=d["sample_cadence_ps"]
    num=int(round(d["horizon_ps"]/cadence))+1
    m={(r["size"],r["field_T"],r["temperature_K"],r["dt_ps"]):r for r in d["cohorts"]}
    assert set(m)=={(48,4,20,.002),(48,4,40,.002),(48,7,20,.002),(48,7,40,.002),
                    (48,7,20,.001),(48,7,40,.001),(64,7,20,.002),(64,7,40,.002),(48,7,0,.002)}
    for p in m.values():
        rows=p["runs"]
        assert len(rows)==p["n"]==len({r["seed"] for r in rows})
        assert p["events"]==sum(r["observed"] for r in rows)
        assert p["survival"]==survival(rows)
        assert p["event_fraction_ci95"]==endpoint_interval(p["events"],p["n"])
        for r in rows:
            visited=r["samples_below_half_charge"]
            assert r["max_unit_norm_error"]<1e-12
            q=[0. if i in visited else -1. for i in range(num)]
            assert bool(visited and visited[-1]==num-1)==(abs(r["final_Q"])<.5)
            assert all(r[k]==v for k,v in loss(q,cadence).items())
    independent=[set(r["seed"] for r in m[48,b,t,.002]["runs"]) for b in (4,7) for t in (20,40)]
    assert len(set.union(*independent))==sum(map(len,independent))
    assert m[48,7,0,.002]["events"]==0
    pairs=[]
    for t in (20,40):
        a={r["seed"]:r for r in m[48,7,t,.002]["runs"]}
        b={r["seed"]:r for r in m[48,7,t,.001]["runs"]}
        assert set(b)<=set(a)
        pairs.append(dict(temperature_K=t,n=len(b),
                          same_event_class=sum(a[k]["observed"]==v["observed"] for k,v in b.items()),
                          same_reported_time=sum(a[k]["time_ps"]==v["time_ps"] for k,v in b.items()),
                          coarse_events=sum(a[k]["observed"] for k in b),
                          fine_events=sum(v["observed"] for v in b.values()),
                          bracket_deltas=[round(a[k]["time_ps"]-v["time_ps"],6)
                                          for k,v in b.items() if a[k]["observed"] and v["observed"]]))
    print(json.dumps(pairs,separators=(",",":")))
    print(f"Audited {sum(r['n'] for r in m.values())} trajectories.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("report",type=Path)
    a=p.parse_args()
    test(json.loads(a.report.read_text()))
