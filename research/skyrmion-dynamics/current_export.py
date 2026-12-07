"""Validate and compact E4 diagnostics; full traces and spin snapshots remain separate."""
import argparse
import json
from pathlib import Path

import numpy as np

TRACE_COLUMNS = ["time_ps", "Q", "dx_nm", "dy_nm", "down_core_area_nm2",
                 "weighted_core_aspect_ratio", "outward_charge"]


def compact(run, detailed=False):
    a, b = run["rows"][0], run["rows"][-1]
    midpoint = next(x for x in run["rows"] if abs(x["time_ps"]-run["pulse_ps"])<1e-9)
    if run["periodic"][1]:
        first_loss = None
    else:
        first_loss = next((round(x["time_ps"], 3) for x in run["rows"] if abs(x["Q"]) < .5), None)
    # Include every observation near first half-charge loss, and the rest at 1.6 ps.
    rows = [x for i,x in enumerate(run["rows"]) if detailed and (
            i % 4 == 0 or x is midpoint or x is b or (first_loss is not None and
              abs(x["time_ps"]-first_loss) < 6))]
    result = dict(
        across="periodic" if run["periodic"][1] else "open",
        dt_fs=round(run["dt_ps"]*1000, 6),
        B_DL_T=run["B_DL_T"], outcome=run["classification"],
        start_Q=a["Q"], pulse_end_Q=midpoint["Q"], final_Q=b["Q"],
        pulse_end_dx_nm=midpoint["dx_nm"], pulse_end_dy_nm=midpoint["dy_nm"],
        final_dx_nm=b["dx_nm"], final_dy_nm=b["dy_nm"],
        final_max_spin_difference=b["max_spin_difference_from_background"],
        first_sublimit_Q_observation_ps=first_loss,
        maximum_pre_normalization_error=run["maximum_pre_normalization_error"],
        maximum_charge_balance_residual=max(abs(x["charge_balance_residual"]) for x in run["rows"])
                                        if "charge_balance_residual" in a else None,
        final_outward_charge=b.get("outward_charge"),
        branch_slip_observations_ps=run.get("sampled_branch_slip_end_times_ps"),
        pulse_max_area_change_nm2=run["pulse_max_area_change_nm2"],
        relaxed_state=run["relaxation"],
    )
    if rows:
        result["trace"] = [[None if x.get(k) is None else round(x[k], 8) for k in TRACE_COLUMNS]
                           for x in rows]
    return result


def export(root, audit_path, low_dir=None):
    sources = sorted(root.glob("*_*.json"))
    raw = {}
    for file in sources:
        run = json.loads(file.read_text())
        across = "periodic" if run["periodic"][1] else "open"
        # A rerun with all diagnostics overwrites the initial pilot.
        raw[across, run["B_DL_T"], int(round(run["dt_ps"]*1000))] = run
    detail = ("material","nx","ny","field_T","polarization","pulse_ps","recovery_ps",
              "diagnostic_cadence_ps","gamma_rad_per_ps_T","damping","method")
    sample = raw["open",1.,1]
    common = {k: sample[k] for k in detail}
    for r in raw.values():
        assert all(r[k] == v for k,v in common.items())
    for across in ["open","periodic"]:
        zero = raw[across,0.,4]
        assert zero["classification"] == "retained"
        assert np.hypot(zero["rows"][-1]["dx_nm"], zero["rows"][-1]["dy_nm"]) < 1e-5
        low = raw[across,.25,2]
        assert low["classification"] == "retained_translated"
        coarse,mid,fine = [raw[across,1.,d] for d in [4,2,1]]
        expected = "lost_and_recovered_background" if across == "open" else "retained_translated"
        assert all(r["classification"]==expected for r in (coarse,mid,fine))
        fine_Q = np.array([x["Q"] for x in fine["rows"]])
        for other in [coarse,mid]:
            np.testing.assert_allclose([x["Q"] for x in other["rows"]], fine_Q, atol=2e-4)
        for ref in [coarse,mid,fine]:
            if across=="periodic":
                end = ref["rows"][-1]
                assert abs(end["dy_nm"]-fine["rows"][-1]["dy_nm"]) < 1e-4
        assert not fine["sampled_branch_slip_end_times_ps"]
        assert max(abs(x["charge_balance_residual"]) for x in fine["rows"]) < 1e-9
    result = dict(schema_version=1, common=common, trace_columns=TRACE_COLUMNS,
                calibration="Field-equivalent model input only; not a current density or laboratory threshold.",
                runs=[compact(r, detailed=(b==1. and d==1)) for (a,b,d),r in sorted(raw.items())],
                kernel_audit=json.loads(audit_path.read_text()))
    if low_dir is not None:
        low = [json.loads(file.read_text()) for file in sorted(low_dir.glob("*_*.json"))]
        assert len(low)==2 and {x["periodic"][1] for x in low} == {False,True}
        for run in low:
            assert run["B_DL_T"]==.02 and run["pulse_ps"]==120 and run["recovery_ps"]==20
            assert run["classification"]=="retained_translated"
            assert not run["sampled_branch_slip_end_times_ps"]
        result["low_torque_control"] = dict(pulse_ps=120., recovery_ps=20., runs=[compact(r) for r in low])
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("runs_dir", type=Path)
    cli.add_argument("audit", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--low", type=Path)
    p=cli.parse_args()
    record=export(p.runs_dir,p.audit,p.low)
    p.out.write_text(json.dumps(record,separators=(",", ":"),allow_nan=False)+"\n")
