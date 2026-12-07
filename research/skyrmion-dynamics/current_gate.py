"""Drive the audited reference model with an explicit damping-like SOT."""
from __future__ import annotations

import argparse
from dataclasses import asdict
from pathlib import Path
import ctypes as ct
import json
import os
import subprocess

import numpy as np
from numpy.ctypeslib import ndpointer
from src.atomistic import Material, TriangularLattice, MU_B_MEV_PER_T

MAT = Material()
GAMMA = .176086   # rad/(ps T)
ALPHA = .1
BIAS = 4.0
POL = [0., 1., 0.]


def load_kernel(path):
    source = Path(__file__).with_name("current_kernel.cpp")
    if not path.exists() or path.stat().st_mtime < source.stat().st_mtime:
        tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
        subprocess.run([os.getenv("CXX", "c++"), "-O3", "-std=c++17", "-fPIC", "-shared",
                        "-o", str(tmp), str(source)], check=True)
        tmp.replace(path)
    lib = ct.CDLL(str(path.absolute()))
    I = ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    F = ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    common = [ct.c_int, ct.c_int, I, I, F, F, F]
    lib.current_rhs.argtypes = common + [F]
    lib.current_rhs.restype = None
    lib.current_integrate.argtypes = common + [ct.c_double, ct.c_int]
    lib.current_integrate.restype = ct.c_double
    return lib


class Driver:
    def __init__(self, lattice, lib, mat=MAT, bias=BIAS, alpha=ALPHA):
        self.lib = lib
        self.lattice = lattice
        self.mat = mat
        self.bias = bias
        self.alpha = alpha
        self.left = np.concatenate([l for l, _, _ in lattice.bonds], dtype=np.int32)
        self.right = np.concatenate([r for _, r, _ in lattice.bonds], dtype=np.int32)
        self.axes = np.concatenate([np.repeat(a[None, :], len(l), axis=0)
                                    for l, _, a in lattice.bonds])
        self.kernel_args = (lattice.nx*lattice.ny, len(self.left), self.left,
                            self.right, self.axes)

    def parameters(self, dl):
        mu = self.mat.moment_bohr*MU_B_MEV_PER_T
        return np.array([self.mat.exchange_mev, self.mat.dmi_mev, self.mat.anisotropy_mev,
                         mu*self.bias, mu, GAMMA, self.alpha, dl, *POL])

    def rhs(self, s, dl):
        out = np.empty(s.shape, dtype=np.float64)
        self.lib.current_rhs(*self.kernel_args, self.parameters(dl), s, out)
        return out

    def advance(self, s, dl, dt, count):
        return self.lib.current_integrate(*self.kernel_args, self.parameters(dl), s, dt, count)


def audit(lib):
    rng = np.random.default_rng(2680)
    cases = []
    for py in [True, False]:
        L = TriangularLattice(7, 8, (True, py))
        a = rng.normal(size=(8, 7, 3))
        a /= np.linalg.norm(a, axis=-1, keepdims=True)
        _, g = L.energy_gradient(a, MAT, BIAS)
        D = Driver(L, lib)
        mu = MAT.moment_bohr*MU_B_MEV_PER_T
        for dl in [0., 0.35, -0.35]:
            F = GAMMA*(np.cross(a, g/mu) + dl*np.cross(a, np.cross(POL, a)))
            f = (F+ALPHA*np.cross(a, F))/(1+ALPHA**2)
            x = D.rhs(a, dl)
            rhs_error = float(np.max(abs(f-x)))
            tangent_error = float(np.max(abs(np.sum(a*x, axis=-1))))
            np.testing.assert_allclose(x, f, atol=2e-13)
            assert tangent_error < 2e-13
            cases.append(dict(periodic_y=py, B_DL_T=dl, rhs_max_error_per_ps=rhs_error,
                              tangent_max_error_per_ps=tangent_error))
        # Conservative energy conservation and damped zero-drive energy decrease.
        for alpha in [0., ALPHA]:
            D = Driver(L, lib, alpha=alpha)
            b = a.copy()
            es = [L.energy_gradient(a, MAT, BIAS)[0].total_mev]
            for _ in range(8):
                D.advance(b, 0., .001, 25)
                es.append(L.energy_gradient(b, MAT, BIAS)[0].total_mev)
            if alpha:
                assert max(np.diff(es)) < 0
            else:
                assert max(abs(np.array(es)-es[0])) < 1e-4
            cases.append(dict(periodic_y=py, damping=alpha, energy_change_meV=es[-1]-es[0],
                              max_energy_increase_meV=float(max(np.diff(es)))))
    # For one orientation with alpha=0 and no physical field/exchange, the
    # projection onto p satisfies d m_p / dt = gamma B_DL (1 - m_p^2).
    D = Driver(TriangularLattice(3, 3, True), lib, mat=Material(0, 0, 0), bias=0, alpha=0)
    b = np.broadcast_to([0., 0., 1.], (3, 3, 3)).copy()
    D.advance(b, .4, .002, 500)
    err = float(np.max(abs(b[..., 1]-np.tanh(GAMMA*.4))))
    assert err < 1e-12
    return dict(random_lattice_cases=cases, torque_only_exact_solution_error=err)


def setup(L):
    from spirit import hamiltonian, simulation, state, system, version
    from field_gate import REVISION, ROT, configure, tangent
    from barrier_gate import on_background, texture

    if version.revision != REVISION:
        raise ValueError(f"Expected Spirit {REVISION}, got {version.version_full}")
    nx, ny = L.nx, L.ny
    with state.State(quiet=True) as s:
        configure(s, nx, ny, False, MAT, BIAS)
        hamiltonian.set_boundary_conditions(s, [*L.periodic, False])

        def relax(a):
            system.get_spin_directions(s)[:] = a.reshape(-1, 3) @ ROT.T
            simulation.start(s, simulation.METHOD_LLG, simulation.SOLVER_LBFGS_OSO,
                             n_iterations=16000, n_iterations_log=16000)
            b = (system.get_spin_directions(s).copy() @ ROT).reshape(ny, nx, 3)
            _, g = L.energy_gradient(b, MAT, BIAS)
            res = float(np.max(np.linalg.norm(tangent(b, g), axis=-1)))
            if res > 2e-6:
                raise RuntimeError(f"Relaxation residual {res:g} meV")
            return b, res

        bg, bg_res = relax(np.broadcast_to([0., 0., 1.], (ny, nx, 3)))
        sk, sk_res = relax(on_background(texture(nx, ny, nx//2+1/3, (ny-1)/2), bg))
    if abs(L.charge(sk)+1) > .005 or abs(L.charge(bg)) > .005:
        raise ValueError("Unexpected initial charge")
    return sk, bg, dict(spirit_version=version.version_full,
                        skyrmion_max_residual_meV=sk_res, background_max_residual_meV=bg_res)


def cycmean(x, weight, period):
    value = np.sum(np.exp((2j*np.pi/period)*x)*weight)
    return float((np.angle(value)/(2*np.pi)*period) % period)


def triangle_q(p, q, r):
    det = np.sum(p*np.cross(q, r), axis=-1)
    denom = 1 + np.sum(p*q+q*r+r*p, axis=-1)
    return np.arctan2(det, denom)/(2*np.pi), det, denom


def boundary_q(before, after):
    """Outward charge through oriented side triangles of the strip in space-time."""
    total = 0.
    for row, direction in [(0, 1), (-1, -1)]:
        a, ap = before[row], after[row]
        b, bp = np.roll(a, -direction, axis=0), np.roll(ap, -direction, axis=0)
        total += float(np.sum(triangle_q(a, b, bp)[0]+triangle_q(a, bp, ap)[0]))
    return total


def diag(L, a, bg):
    j, i = np.indices((L.ny, L.nx))
    p, q, r = a.reshape(-1, 3)[L.triangles].transpose(1, 0, 2)
    omega, det, denom = triangle_q(p, q, r)
    # Squared local background deficit tracks the core rather than distant waves.
    w = np.maximum(bg[..., 2]-a[..., 2], 0)**2
    core_exists = w.sum() > 0 and np.any(a[..., 2]<0)
    center_i = cycmean(i, w, L.nx) if core_exists else None
    center_j = (cycmean(j, w, L.ny) if L.periodic[1] else float((j*w).sum()/w.sum())) if core_exists else None
    if core_exists:
        # A shape metric distinct from translation and from the threshold area.
        di = (i-center_i+L.nx/2) % L.nx - L.nx/2
        dj = j-center_j
        if L.periodic[1]:
            dj = (dj+L.ny/2) % L.ny - L.ny/2
        xy = MAT.spacing_nm*np.array([di+dj/2, dj*np.sqrt(3)/2]).reshape(2, -1)
        xy -= (xy @ w.ravel()/w.sum())[:, None]
        axes2 = np.linalg.eigvalsh((xy*w.ravel())@xy.T/w.sum())
        weighted_aspect = float(np.sqrt(axes2[1]/axes2[0])) if axes2[0] > 1e-15 else None
    else:
        weighted_aspect = None
    (k,) = np.unravel_index(np.argmax(abs(omega)), omega.shape)
    near = np.flatnonzero(denom < 0)
    edge_nm = (min(center_j, L.ny-1-center_j)*MAT.spacing_nm*np.sqrt(3)/2
               if core_exists and not L.periodic[1] else None)
    cell_area = MAT.spacing_nm**2*np.sqrt(3)/2
    area_nm2 = float(np.count_nonzero(a[..., 2] < 0)*cell_area)
    return dict(Q=float(omega.sum()), i=center_i, j=center_j, down_core_area_nm2=area_nm2,
                weighted_core_aspect_ratio=weighted_aspect,
                min_mz=float(a[..., 2].min()), background_min_mz=float(bg[..., 2].min()),
                max_spin_difference_from_background=float(np.max(np.linalg.norm(a-bg, axis=-1))),
                max_abs_triangle_q=float(abs(omega[k])),
                max_abs_triangle_q_row_sites=L.triangles[k].__floordiv__(L.nx).tolist(),
                minimum_abs_det_negative_denom=(float(np.min(abs(det[near]))) if len(near) else None),
                core_edge_distance_nm=edge_nm)


def unwrap(rows, L):
    prev = [None, None]
    unwrapped = [0., 0.]
    for d in rows:
        if d["i"] is None:
            d.update(dx_nm=None, dy_nm=None)
            prev = [None, None]
            continue
        x = [d["i"], d["j"]]
        for k, (n, wraps) in enumerate(zip([L.nx, L.ny], L.periodic)):
            if prev[k] is not None:
                z = x[k]-prev[k]
                if wraps:
                    z = (z+n/2) % n - n/2
                unwrapped[k] += z
        prev = x
        d.update(dx_nm=MAT.spacing_nm*(unwrapped[0]+unwrapped[1]/2),
                 dy_nm=MAT.spacing_nm*np.sqrt(3)/2*unwrapped[1])


def integrate(L, kernel, dt, dl, pulse, recovery, cadence, snapshots=None):
    D = Driver(L, kernel)
    a, bg, info = setup(L)
    rows = []
    frames = []
    max_raw_norm_deviation = 0.
    now = 0
    previous = None
    outward = 0.

    def sample(time, phase):
        nonlocal previous, outward
        d = diag(L, a, bg)
        if not L.periodic[1] and previous is not None:
            outward += boundary_q(previous, a)
        previous = a.copy()
        d["outward_charge"] = outward
        d["charge_balance_residual"] = float(d["Q"] - (rows[0]["Q"] if rows else d["Q"]) + outward)
        rows.append(dict(time_ps=time, phase=phase, **d))

    for duration, torque in [(pulse, dl), (recovery, 0.)]:
        chunk = round(cadence/dt)
        steps = round(duration/dt)
        if not (np.isclose(steps*dt, duration, atol=1e-10, rtol=0) and
                np.isclose(chunk*dt, cadence, atol=1e-10, rtol=0) and chunk):
            raise ValueError("Pulse, recovery and cadence must align to integration timestep.")
        for i in range(0, steps, chunk):
            sample((now+i)*dt, "pulse" if now==0 else "recovery")
            if snapshots is not None:
                frames.append(a.copy())
            m = min(chunk, steps-i)
            max_raw_norm_deviation = max(max_raw_norm_deviation, D.advance(a, torque, dt, m),
                                         D.advance(bg, torque, dt, m))
        now += steps
    assert np.all(np.isfinite(a)) and max_raw_norm_deviation < .01
    sample(now*dt, "end")
    if snapshots is not None:
        np.savez_compressed(snapshots, spins=np.array([*frames, a]), time_ps=[r["time_ps"] for r in rows])
    unwrap(rows, L)
    first, last = rows[0], rows[-1]
    if last["background_min_mz"] > 0 and abs(last["Q"]) < .1 and last["min_mz"] > 0             and last["max_spin_difference_from_background"] < .05:
        classification = "lost_and_recovered_background"
    elif abs(last["Q"]+1) < .1 and last["i"] is not None:
        moved = np.hypot(last["dx_nm"], last["dy_nm"])
        classification = "retained_translated" if moved >= MAT.spacing_nm else "retained"
    else:
        classification = "unresolved_final_state"
    q_change = [b["time_ps"] for a, b in zip(rows, rows[1:]) if abs(a["Q"]-b["Q"]) > .5]
    branch_slips = [b["time_ps"] for a, b in zip(rows, rows[1:])
                    if abs(a["charge_balance_residual"]-b["charge_balance_residual"]) > .5]
    return dict(material=asdict(MAT), periodic=list(L.periodic), nx=L.nx, ny=L.ny,
                method="explicit RK4, normalize once after each step", dt_ps=dt,
                diagnostic_cadence_ps=cadence, gamma_rad_per_ps_T=GAMMA,
                field_T=BIAS, B_DL_T=dl, pulse_ps=pulse, recovery_ps=recovery,
                polarization=POL, damping=ALPHA, maximum_pre_normalization_error=max_raw_norm_deviation,
                relaxation=info, classification=classification,
                sampled_Q_jump_end_times_ps=q_change, sampled_branch_slip_end_times_ps=branch_slips,
                pulse_max_area_change_nm2=max(abs(a["down_core_area_nm2"]-first["down_core_area_nm2"])
                                             for a in rows if a["time_ps"]<=pulse),
                rows=rows)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--kernel", type=Path, default=Path("/tmp/spin-current-kernel.so"))
    cli.add_argument("--snapshot", type=Path)
    cli.add_argument("--size", type=int, default=48)
    cli.add_argument("--periodic", action="store_true", help="Also wrap across the strip (otherwise open).")
    cli.add_argument("--dt", type=float, default=.004)
    cli.add_argument("--dl", type=float, default=.5)
    cli.add_argument("--pulse", type=float, default=60.)
    cli.add_argument("--recovery", type=float, default=20.)
    cli.add_argument("--cadence", type=float, default=.4)
    cli.add_argument("--audit", action="store_true")
    o = cli.parse_args()
    kernel = load_kernel(o.kernel)
    record = (audit(kernel) if o.audit else
              integrate(TriangularLattice(o.size, o.size, (True, o.periodic)), kernel,
                        o.dt, o.dl, o.pulse, o.recovery, o.cadence, o.snapshot))
    o.out.write_text(json.dumps(record, separators=(",", ":"), allow_nan=False)+"\n")
    if not o.audit:
        print(o.out, record["classification"], record["rows"][-1], flush=True)


if __name__ == "__main__":
    main()
