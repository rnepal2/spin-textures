"""Guard every presentation claim against its saved simulation diagnostics."""
import argparse
import json
from pathlib import Path

import numpy as np


def validate(records, old):
    runs = {(r["across"],r["B_DL_T"],r["pulse_ps"],r["dt_fs"]):r for r in records["runs"] if r["recovery_ps"]==20}
    assert len(runs)==16
    position=lambda a,b,t,d=4: runs[a,b,t,d]["pulse_end"]
    coordinates=lambda r: [r["dx_nm"],r["dy_nm"]]
    drifts=[]
    for a in ("periodic","open"):
        zero=runs[a,0.,320,4]
        drift=np.linalg.norm(coordinates(zero["final"]))
        assert drift<3e-5
        drifts.append(float(drift))
        pos,neg=position(a,.005,160),position(a,-.005,160)
        assert pos["dx_nm"]>0 and pos["dy_nm"]>0
        np.testing.assert_allclose(coordinates(pos),-np.array(coordinates(neg)),atol=1e-5)
        fine=position(a,.005,160,2)
        np.testing.assert_allclose(coordinates(pos),coordinates(fine),atol=5e-4)
        assert position(a,.02,160)["dy_nm"]>2.5*pos["dy_nm"]
    short4,short2=(runs["open",1.,24,d] for d in (4,2))
    assert abs(short4["final"]["Q"]+1)<.005 and abs(short2["final"]["Q"]+1)<.005
    np.testing.assert_allclose(coordinates(short4["final"]),coordinates(short2["final"]),atol=1e-3)
    recovered={(r["pulse_ps"],r["dt_fs"]):r for r in records["runs"] if r["recovery_ps"]==80}
    retained=recovered[24,4]
    assert abs(retained["final"]["Q"]+1)<.005
    for step in (2,4):
        delayed=recovered[36,step]
        assert delayed["half_charge_crossing_ps"]==[48.,50.]
        assert delayed["classification"]=="lost_and_recovered_background"
        assert abs(delayed["final"]["final_outward_charge"]+1)<2e-6
    assert recovered[40,2]["classification"]=="lost_and_recovered_background"
    wide={r["across"]:r["pulse_end"] for r in records["width_control"]["runs"]}
    assert np.linalg.norm(np.array(coordinates(wide["periodic"]))-
                          coordinates(position("periodic",.005,160)))<1e-3
    assert abs(wide["open"]["Q"]+1)<1e-5
    bulk_angle=wide["periodic"]["net_angle_deg"]
    assert abs(wide["open"]["net_angle_deg"]-bulk_angle)<2.
    assert abs(position("open",.005,160)["net_angle_deg"]-bulk_angle)>10.
    across_160=position("periodic",.005,160)["dy_nm"]
    np.testing.assert_allclose(position("periodic",.005,320)["dy_nm"],2*across_160,rtol=.003)
    np.testing.assert_allclose(position("periodic",.02,160)["dy_nm"],4*across_160,rtol=.003)
    for r in records["width_control"]["runs"]:
        assert not r["branch_slips_ps"] and r["charge_balance_max"]<1e-8
    outcomes=[x for x in old["runs"] if x["B_DL_T"]==1 and x["dt_fs"] in (1,2,4)]
    assert len(outcomes)==6
    for r in outcomes:
        if r["across"]=="open":
            assert abs(r["final_Q"])<1e-6
            if r["dt_fs"] in (1,2):
                assert abs(r["final_outward_charge"]+1)<2e-6
        else:
            assert abs(r["final_Q"]+1)<2e-6
        if r["dt_fs"] in (1,2):
            assert r["maximum_charge_balance_residual"]<1e-8
    for r in records["runs"]:
        if abs(r["B_DL_T"])<=.02:
            assert abs(r["final"]["Q"]+1)<1e-5
        assert not r["branch_slips_ps"] and r["charge_balance_max"]<1e-8 and r["norm_error"]<1e-7
    w=records["rigid_periodic_check_5mT"][1]
    p=position("periodic",.005,160)
    assert abs(w["angle_deg"]-p["net_angle_deg"])<.5
    assert abs(w["velocity_nm_per_ps"][1]-p["dy_nm"]/160)<5e-6
    return dict(cases=len(records["runs"])+len(wide),baseline_cases=len(outcomes),max_zero_centroid_drift_nm=max(drifts),
                thiele_minus_observed_deg=w["angle_deg"]-p["net_angle_deg"],
                max_charge_balance=max(r["charge_balance_max"] for r in runs.values()))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("data",type=Path)
    p.add_argument("baseline",type=Path)
    a=p.parse_args()
    print(json.dumps(validate(json.loads(a.data.read_text()),json.loads(a.baseline.read_text())),indent=2))
