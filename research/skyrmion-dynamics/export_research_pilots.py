"""Keep the browser's first-series data small and tied to the saved calculations."""
import argparse
import json
from pathlib import Path


def export(root, thermal_name):
    def read(name):
        return json.loads((root / name).read_text())

    heat = read(thermal_name)
    cohorts = [
        dict(field_T=c["field_T"], temperature_K=c["temperature_K"],
             window_ps=c["observation_window_ps"], n=len(c["trajectories"]),
             events=sum(t["observed"] for t in c["trajectories"]),
             ci95=[round(x, 4) for x in c["event_fraction_ci95"]])
        for c in heat["conditions"]
        if c["dt_ps"] == .001 and c["temperature_K"] == 20.
    ]
    assert {c["field_T"] for c in cohorts} == {4.,7.}
    assert len(cohorts) == 2 and len({(c["n"], c["window_ps"]) for c in cohorts}) == 1

    pulse = read("current-pulse-study.json")
    pair = {c["across"]:c for c in pulse["runs"] if c["dt_fs"]==1 and c["B_DL_T"]==1}
    assert abs(pair["open"]["final_Q"]) < .01
    assert abs(pair["periodic"]["final_Q"]+1) < .01
    assert abs(pair["open"]["final_outward_charge"]+1) < .01

    defect = read("defect-48.json")
    clean, soft = [next(c for c in defect["cases"] if c["delta_K_peak_meV"] == k)
                   for k in (0.,-.25)]
    brackets = [c["field_continuation"]["bracket_T"] for c in (clean,soft)]
    assert brackets[0][1] < brackets[1][0] and brackets[1][0]-brackets[0][0] > .7
    assert all(r["result"]=="retained" and abs(r["Q"]+1)<1e-6 for r in soft["relaxed"])

    refs = read("phase-reference.json")
    exact = {k: refs["models"][k]["zero_a_h_exact"] for k in ("rashba","mixed_5_to_1")}
    relaxed = read("phase-relaxation-rashba.json")["points"]
    benchmark = relaxed[0]
    assert (benchmark["a"],benchmark["h"]) == (0.,.7)
    energies = benchmark["candidate_summary"]
    assert all(c["passed_seeded_candidate_checks"] for c in energies.values())
    assert energies["SkX"]["energy"] < min(
        energies["SC"]["energy"],benchmark["uniform_energy"],benchmark["cycloid_x_energy"])
    return dict(
        heat=dict(cohorts=sorted(cohorts,key=lambda c:c["field_T"]), shape=heat["shape"],
                  dt_fs=1, event_definition=heat["event_definition"]),
        torque=dict(pulse_ps=pulse["common"]["pulse_ps"], recovery_ps=pulse["common"]["recovery_ps"],
                    open_Q=round(pair["open"]["final_Q"],4), periodic_Q=round(pair["periodic"]["final_Q"],4),
                    periodic_transverse_nm=round(abs(pair["periodic"]["final_dy_nm"]),2),
                    open_outward_Q=round(pair["open"]["final_outward_charge"],4)),
        defect=dict(sigma_nm=defect["sigma_nm"], peak_meV=soft["delta_K_peak_meV"],
                    energy_shift_meV=round(soft["relaxed"][0]["excess_vs_clean_skyrmion_meV"],3),
                    clean_bracket_T=brackets[0], soft_bracket_T=brackets[1]),
        phase=dict(rashba_pitch=round(exact["rashba"]["pitch"],4),
                   mixed_pitch=round(exact["mixed_5_to_1"]["pitch"],4),
                   sample_a=benchmark["a"],sample_h=benchmark["h"],
                   sample_skx=round(energies["SkX"]["energy"],6),
                   sample_square=round(energies["SC"]["energy"],6)),
    )


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("thermal_name")
    p.add_argument("output",type=Path)
    a=p.parse_args()
    a.output.write_text(json.dumps(export(a.results,a.thermal_name),indent=2,allow_nan=False)+"\n")
