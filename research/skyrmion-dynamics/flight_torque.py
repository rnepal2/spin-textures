"""Matched torque-amplitude, polarity, pulse-duration, and timestep controls."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np

from current_gate import ALPHA, BIAS, GAMMA, MAT, POL, integrate, load_kernel, setup
from src.atomistic import TriangularLattice


# Across strip, field-equivalent torque (T), pulse (ps), recovery (ps), step (ps).
# Baseline 1T x 60ps at 1/2/4fs is retained in current-pulse-study.json.
CASES = [
    ("periodic", .005, 160, 20, .004),
    ("open", .005, 160, 20, .004),
    ("periodic", -.005, 160, 20, .004),
    ("open", -.005, 160, 20, .004),
    ("periodic", .005, 320, 20, .004),
    ("periodic", .005, 160, 20, .002),
    ("open", .005, 160, 20, .002),
    ("periodic", .020, 160, 20, .004),
    ("open", .020, 160, 20, .004),
    ("periodic", 0., 320, 20, .004),
    ("open", 0., 320, 20, .004),
    ("open", 1., 24, 20, .004),
    ("open", 1., 24, 20, .002),
    ("periodic", 1., 24, 20, .004),
    ("open", 1., 36, 20, .002),
    ("open", 1., 40, 20, .002),
    ("open", 1., 36, 80, .002),
    ("open", 1., 40, 80, .002),
    ("open", 1., 24, 80, .004),
    ("open", 1., 36, 80, .004),
]
WIDE_CASES = [("periodic", .005,160,20,.004), ("open", .005,160,20,.004)]
COLUMNS = ["time_ps", "Q", "dx_nm", "dy_nm", "outward_charge",
           "charge_balance_residual", "core_edge_distance_nm"]


def select_position(row):
    x,y = row["dx_nm"],row["dy_nm"]
    return dict(dx_nm=x, dy_nm=y,
                net_angle_deg=float(np.degrees(np.arctan2(y,x))) if x is not None and (x or y) else None,
                Q=row["Q"], final_outward_charge=row["outward_charge"],
                edge_distance_nm=row["core_edge_distance_nm"])


def compact(run):
    rows = run["rows"]
    at_off = next(r for r in rows if abs(r["time_ps"]-run["pulse_ps"])<1e-10)
    pairs = zip(rows,rows[1:])
    crossing = next(([a["time_ps"],b["time_ps"]] for a,b in pairs
                     if abs(a["Q"])>=.5 and abs(b["Q"])<.5),None)
    trace = [[round(v,9) if v is not None else None for v in (r[k] for k in COLUMNS)]
             for r in rows]
    return dict(across="periodic" if run["periodic"][1] else "open",
                B_DL_T=run["B_DL_T"], pulse_ps=run["pulse_ps"],
                recovery_ps=run["recovery_ps"], dt_fs=run["dt_ps"]*1000,
                pulse_end=select_position(at_off), final=select_position(rows[-1]),
                classification=run["classification"], half_charge_crossing_ps=crossing,
                charge_balance_max=max(abs(r["charge_balance_residual"]) for r in rows),
                branch_slips_ps=run["sampled_branch_slip_end_times_ps"],
                norm_error=run["maximum_pre_normalization_error"], trace=trace)


def run(case,lib,out,ny=48):
    across,b,pulse,recovery,dt = case
    key=f"{across}-{b:+g}-{pulse}-{dt*1000:g}fs"
    if ny != 48:
        key += f"-ny{ny}"
    if recovery != 20:
        key += f"-r{recovery}"
    p=out/f"{key}.json"
    if p.exists():
        return json.loads(p.read_text())
    result = compact(integrate(TriangularLattice(48,ny,(True,across=="periodic")),
                               lib,dt,b,pulse,recovery,2.))
    p.write_text(json.dumps(result,separators=(",",":"),allow_nan=False)+"\n")
    print(key,result["pulse_end"],result["final"],flush=True)
    return result


def thiele_check():
    """Rigid continuum projection, using the actual relaxed periodic atomistic state."""
    L=TriangularLattice(48,48,(True,True))
    spin,_,_=setup(L)
    cell=MAT.spacing_nm**2*np.sqrt(3)/2
    G=4*np.pi*L.charge(spin)
    cases=[]
    for order in (2,4):
        def derivative(axis):
            v=lambda n: np.roll(spin,-n,axis=axis)
            if order==2:
                return (v(1)-v(-1))/(2*MAT.spacing_nm)
            return (v(-2)-8*v(-1)+8*v(1)-v(2))/(12*MAT.spacing_nm)
        dx=derivative(1)
        dy=(derivative(0)-dx/2)*2/np.sqrt(3)
        D=cell*np.array([[np.vdot(f,g) for g in (dx,dy)] for f in (dx,dy)])
        I=cell*np.array([(np.cross(spin,d)@POL).sum() for d in (dx,dy)])
        F=GAMMA*.005*I
        v=np.linalg.solve(ALPHA*D+np.array([[0,-G],[G,0]]),F)
        cases.append(dict(spatial_difference_order=order,D=D.tolist(),G=G,
                          torque_projection_I_nm=I.tolist(),velocity_nm_per_ps=v.tolist(),
                          angle_deg=float(np.degrees(np.arctan2(v[1],v[0])))))
    return cases


def slim(run):
    """Thin the web-sized archive, retaining pulse switch, endpoints and loss brackets."""
    crossing=run["half_charge_crossing_ps"] or []
    trace=[q for q in run["trace"] if q[0]%8==0 or q[0]==run["pulse_ps"] or
           q[0]==run["pulse_ps"]+run["recovery_ps"] or q[0] in crossing]
    return dict(run,trace=trace)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work",type=Path)
    cli.add_argument("output",type=Path)
    cli.add_argument("--workers",type=int,default=2)
    a=cli.parse_args()
    a.work.mkdir(parents=True,exist_ok=True)
    lib=load_kernel(a.work/"flight_torque_kernel.so")
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        rows=list(pool.map(lambda c: run(c,lib,a.work),CASES))
        wide=list(pool.map(lambda c: run(c,lib,a.work,ny=64),WIDE_CASES))
    record=dict(field_T=BIAS,polarization=POL,damping=ALPHA,
                size=[48,48],trace_columns=COLUMNS, diagnostic_cadence_ps=2.,
                run_description="T labels are field-equivalent damping-like torque, not applied B or calibrated current.",
                archived_trace="8 ps spacing plus switch, final and any half-charge bracket; diagnostics use 2 ps.",
                rigid_periodic_check_5mT=thiele_check(),runs=[slim(r) for r in rows],
                width_control=dict(size=[48,64],runs=[slim(r) for r in wide]))
    a.output.write_text(json.dumps(record,separators=(",",":"),allow_nan=False)+"\n")


if __name__=="__main__":
    main()
