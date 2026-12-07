"""Verify presentation headline values against the machine-readable run records."""
from pathlib import Path
from math import isclose
from statistics import mean
import argparse
import json


ROOT = Path(__file__).with_name("results")


def read(name):
    return json.loads((ROOT / name).read_text())


def present(check_heat=True):
    f = read("flight_field_matrix.json")
    assert len(f["matrix"]) == f["n_runs"] >= 61
    def case(ramp, window):
        return next(r for r in f["matrix"] if (r["size"], r["dt_ps"], r["peak_T"],
                    r["ramp_ps"], r["pulse_window_ps"]) == (48, .001, 8., ramp, window))
    assert case(4.4, 16.)["outcome"] == "lost" and case(4.5, 16.)["outcome"] == "retained"
    short = case(0., 1.15)
    assert short["sampled_jump_brackets_ps"] == [[2.2, 2.25]]
    assert short["sampled_jump_brackets_ps"][0][0] > short["pulse_window_ps"]

    torque = read("flight_torque-study.json")
    def weak(r):
        return (r["B_DL_T"], r["pulse_ps"], r["recovery_ps"], r["dt_fs"]) == (.005,160,20,4)
    angles = [next(r for r in rows if r["across"]==boundary and weak(r))["pulse_end"]["net_angle_deg"]
              for rows,boundary in ((torque["runs"],"periodic"),(torque["runs"],"open"),
                   (torque["width_control"]["runs"],"open"))]
    assert all(isclose(a,b,abs_tol=.1) for a,b in zip(angles,(82.63,66.78,81.54)))
    delayed = [r for r in torque["runs"] if r["across"]=="open" and r["B_DL_T"]==1
               and r["pulse_ps"]==36 and r["recovery_ps"]==80]
    assert {r["dt_fs"] for r in delayed} == {2,4}
    assert all(r["classification"]=="lost_and_recovered_background" and
               r["half_charge_crossing_ps"]==[48,50] and
               abs(r["final"]["final_outward_charge"]+1)<1e-5 for r in delayed)

    g = read("flight-gradient-size-check.json")["cases"][0]
    doses = []
    assert len(g["dose"]) == 4
    for row in g["dose"]:
        c = next(v for v in row["cohorts"] if v["dt_ps"]==.002)
        s = c["summary"]
        endpoints = c["seed_endpoints"]
        assert len(endpoints) == s["complete_seed_triplets"] == 10
        assert all(not any(e[2]) for e in endpoints)
        paired_y = [(e[1][2][1]-e[1][0][1])/2 for e in endpoints]
        assert min(paired_y)>0 and isclose(mean(paired_y),s["drift"]["odd_gradient"]["mean_nm"][1],abs_tol=1e-6)
        doses.append([row["initial_slope_K_per_nm"],mean(paired_y)])
    assert all(b[1]>a[1] for a,b in zip(doses,doses[1:]))

    defect = read("flight_defect_saddle.json")["cases"]
    assert len(defect)==8 and all(c["status"]=="validated_centered_index_one" for c in defect)
    barriers = [[c["amplitude_meV"],c["barrier_meV"]] for c in defect if c["size"]==48]
    assert isclose(barriers[0][1],37.68645,abs_tol=.0001)
    assert isclose(barriers[-1][1],46.957,abs_tol=.001)

    heat=None
    if check_heat:
        d=read("flight_heat_survival.json")
        heat=sorted((c["field_T"],c["temperature_K"],c["events"],c["n"]) for c in d["cohorts"]
                  if c["size"]==48 and c["dt_ps"]==.002 and c["temperature_K"]>0)
        assert [(b,t) for b,t,_,_ in heat] == [(4,20),(4,40),(7,20),(7,40)]
        assert all(n==24 and 0<=events<=n for _,_,events,n in heat)
        assert d["observe_onset_through_ps"]==18 and d["horizon_ps"]==20
    return dict(field_cases=f["n_runs"],torque_angles_deg=angles,gradient_doses=doses,
                defect_barriers_48_meV=barriers,thermal_primary=heat)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--skip-heat",action="store_true",help="Check finished deterministic exhibits only.")
    a=p.parse_args()
    print(json.dumps(present(not a.skip_heat),indent=2))
