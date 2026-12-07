"""Check the triangular reference Hamiltonian against Spirit, then continue a skyrmion."""
import argparse
from dataclasses import asdict
import json
from math import sqrt
from pathlib import Path

import numpy as np
from spirit import geometry, hamiltonian, simulation, state, system, version
from spirit.parameters import llg

from src.atomistic import Material, TriangularLattice

REVISION = "e82250d3b1441"
MAT = Material()
FORCE_TOL = 1e-7
RESIDUAL_LIMIT_MEV = 2e-6
# Spirit hex2d60 has its first primitive vector at -30 degrees.
ROT = np.array([[sqrt(3)/2, .5, 0], [-.5, sqrt(3)/2, 0], [0, 0, 1]])


def configure(p, nx, ny, periodic, mat, field_t):
    geometry.set_n_cells(p, [nx, ny, 1])
    geometry.set_bravais_lattice_type(p, geometry.BRAVAIS_LATTICE_HEX2D_60)
    geometry.set_lattice_constant(p, 10 * mat.spacing_nm)  # Spirit uses Å.
    geometry.set_mu_s(p, mat.moment_bohr)
    hamiltonian.set_boundary_conditions(p, [periodic, periodic, False])
    hamiltonian.set_field(p, field_t, [0, 0, 1])
    hamiltonian.set_exchange(p, 1, [mat.exchange_mev])
    # Spirit’s inverse Néel enum maps to ẑ × r under the reference Hamiltonian sign.
    hamiltonian.set_dmi(p, 1, [mat.dmi_mev], hamiltonian.CHIRALITY_NEEL_INVERSE)
    hamiltonian.set_anisotropy(p, mat.anisotropy_mev, [0, 0, 1])
    hamiltonian.set_ddi(p, hamiltonian.DDI_METHOD_NONE)
    pos = geometry.get_positions(p).reshape(ny, nx, 3) @ ROT
    spacing = 10 * mat.spacing_nm
    np.testing.assert_allclose(pos[0, 1]-pos[0, 0], [spacing, 0, 0], atol=1e-6)
    np.testing.assert_allclose(pos[1, 0]-pos[0, 0], [spacing/2, spacing*sqrt(3)/2, 0], atol=1e-6)
    llg.set_output_general(p, any=False)
    llg.set_convergence(p, FORCE_TOL)


def tangent(spins, g):
    return g - np.sum(spins * g, axis=-1, keepdims=True) * spins


def compare(lattice_cases=None):
    rng = np.random.default_rng(91159)
    if lattice_cases is None:
        lattice_cases = [(9, 7, False), (9, 7, True)]
    results = []
    for nx, ny, periodic in lattice_cases:
        L = TriangularLattice(nx, ny, periodic)
        a = rng.normal(size=(ny, nx, 3))
        a /= np.linalg.norm(a, axis=-1, keepdims=True)
        for interaction, mat, B in [
            ("exchange", Material(MAT.exchange_mev, 0, 0), 0),
            ("dmi", Material(0, MAT.dmi_mev, 0), 0),
            ("anisotropy", Material(0, 0, MAT.anisotropy_mev), 0),
            ("zeeman", Material(0, 0, 0), 4),
            ("all", MAT, 4),
        ]:
            with state.State(quiet=True) as p:
                if isinstance(periodic, tuple):
                    configure(p, nx, ny, False, mat, B)
                    hamiltonian.set_boundary_conditions(p, [*periodic, False])
                else:
                    configure(p, nx, ny, periodic, mat, B)
                system.get_spin_directions(p)[:] = a.reshape(-1, 3) @ ROT.T
                system.update_data(p)
                e, g = L.energy_gradient(a, mat, B)
                err = float(system.get_energy(p) - e.total_mev)
                # Compare directional derivatives of Spirit energy, not its cached field.
                errors = []
                for _ in range(5):
                    u = tangent(a, rng.normal(size=a.shape))
                    u /= np.linalg.norm(u)
                    es = []
                    for step in (-.005, .005):
                        b = a + step * u
                        b /= np.linalg.norm(b, axis=-1, keepdims=True)
                        system.get_spin_directions(p)[:] = b.reshape(-1, 3) @ ROT.T
                        system.update_data(p)
                        es.append(system.get_energy(p))
                    errors.append(abs((es[1]-es[0])/.01 - np.sum(g*u)))
                f = max(errors)
                if abs(err)/a.shape[0]/a.shape[1] > 1e-5 or f > 5e-4:
                    raise AssertionError((interaction, periodic, err, f))
                results.append(dict(periodic=periodic, interaction=interaction,
                                    energy_error_mev_per_spin=err/(nx*ny),
                                    max_directional_derivative_error_mev=f))
    return results


def seed(n, offset):
    j, i = np.indices((n, n))
    x = i-n/2-offset + (j-n/2-offset)/2
    y = (j-n/2-offset)*sqrt(3)/2
    r = np.hypot(x, y)
    th = np.pi*np.clip((10-r)/9, 0, 1)
    return np.stack((-np.sin(th)*x/np.maximum(r, 1e-12),
                     -np.sin(th)*y/np.maximum(r, 1e-12), np.cos(th)), axis=-1)


def tangent_hessian(L, a, B):
    """Constrained Hessian in two orthonormal tangent axes at each site."""
    from scipy.sparse import coo_matrix

    m = a.reshape(-1, 3)
    _, g = L.energy_gradient(a, MAT, B)
    g = g.reshape(m.shape)
    p = np.cross(m, np.eye(3)[np.argmin(abs(m), axis=1)])
    p /= np.linalg.norm(p, axis=1, keepdims=True)
    u = np.stack((p, np.cross(m, p)), axis=-1)
    i = np.arange(len(m))
    D = -(g*m).sum(axis=1)[:, None, None]*np.eye(2)
    D -= 2*MAT.anisotropy_mev*u[:, 2, :, None]*u[:, 2, None, :]
    row, col, val = [], [], []
    def add(s1, s2, block):
        shape = block.shape
        row.append(np.broadcast_to(2*s1[:, None, None]+np.arange(2)[None, :, None], shape).ravel())
        col.append(np.broadcast_to(2*s2[:, None, None]+np.arange(2)[None, None, :], shape).ravel())
        val.append(block.ravel())
    add(i, i, D)
    for l, r, axis in L.bonds:
        C = -MAT.exchange_mev*np.eye(3) + MAT.dmi_mev*np.cross(axis, np.eye(3)).T
        v = u[l].transpose(0, 2, 1) @ C @ u[r]
        add(l, r, v)
        add(r, l, v.transpose(0, 2, 1))
    M = coo_matrix((np.concatenate(val), (np.concatenate(row), np.concatenate(col))),
                   shape=(2*len(m),)*2).tocsr()
    return M, u, np.einsum("nia,ni->na", u, g).ravel()


def tangent_modes(L, a, B, k=1):
    from scipy.sparse.linalg import eigsh
    M, u, _ = tangent_hessian(L, a, B)
    w, v = eigsh(M, k=k, which="SA", tol=1e-9, v0=np.random.default_rng(818).normal(size=M.shape[0]))
    modes = np.einsum("nia,nak->nik", u, v.reshape(-1, 2, k)).reshape(*a.shape, k)
    return w, modes


def lowest_mode(L, a, B):
    w, modes = tangent_modes(L, a, B)
    dv = modes[..., 0]
    def displacement(eps):
        b = a+eps*dv
        return b/np.linalg.norm(b, axis=-1, keepdims=True)
    e0 = L.energy_gradient(a, MAT, B)[0].total_mev
    eps = .003
    curvature = (sum(L.energy_gradient(displacement(t), MAT, B)[0].total_mev
                     for t in (eps, -eps)) - 2*e0)/eps**2
    if abs(w[0]-curvature) > .002:
        raise AssertionError((w[0], curvature))
    return dict(field_T=B, lowest_tangent_eigenvalue_meV=float(w[0]),
                numerical_curvature_meV=float(curvature))


def continuation(n, step, cap, offset, modes=False):
    L = TriangularLattice(n, n, True)
    rows = []
    with state.State(quiet=True) as p:
        configure(p, n, n, True, MAT, 4)
        spins = system.get_spin_directions(p)
        def relax(B, initial):
            hamiltonian.set_field(p, B, [0, 0, 1])
            spins[:] = initial.reshape(-1, 3) @ ROT.T
            run = simulation.start(p, simulation.METHOD_LLG, simulation.SOLVER_LBFGS_OSO,
                                   n_iterations=4000, n_iterations_log=4000)
            a = (spins @ ROT).reshape(n, n, 3)
            assert np.max(abs(np.linalg.norm(a, axis=-1)-1)) < 5e-12
            e, g = L.energy_gradient(a, MAT, B)
            q = L.charge(a)
            f = float(np.max(np.linalg.norm(tangent(a, g), axis=-1)))
            mz = float(a[:, :, 2].min())
            result = ("unresolved" if f > RESIDUAL_LIMIT_MEV else
                      "skyrmion" if abs(q+1)<1e-5 and mz < 0 else
                      "uniform" if abs(q)<1e-5 and mz > .99999 else "other")
            record = dict(B_T=B, Q=q, max_tangent_residual_meV=f, min_mz=mz, result=result,
                          iterations=run.total_iterations,
                          energy_above_uniform_meV=e.total_mev + n*n*(
                             3*MAT.exchange_mev + MAT.anisotropy_mev + MAT.moment_bohr*.0578838*B))
            rows.append(record)
            print(n, record, flush=True)
            return a, result
        a, result = relax(4, seed(n, offset))
        if result != "skyrmion":
            return dict(size=n, seed_offset=offset, status="initial_state_unresolved", rows=rows)
        low = 4.
        stability = [lowest_mode(L, a, low)] if modes else []
        for B in np.arange(4.+step, cap+1e-8, step):
            cand, result = relax(float(B), a)
            if result == "skyrmion":
                low, a = float(B), cand
                continue
            if result != "uniform":
                return dict(size=n, seed_offset=offset, status="unresolved", rows=rows)
            high = float(B)
            break
        else:
            return dict(size=n, seed_offset=offset, status="no_loss_in_range", rows=rows)
        while high-low > .05:
            B = (high+low)/2
            cand, result = relax(B, a)
            if result == "skyrmion":
                low, a = B, cand
            elif result == "uniform":
                high = B
            else:
                return dict(size=n, seed_offset=offset, status="unresolved", rows=rows)
        if modes:
            stability.append(lowest_mode(L, a, low))
        return dict(size=n, seed_offset=offset, status="bracketed_relaxation_outcomes",
                    coarse_step_T=step, bracket_T=[low, high], rows=rows, stability=stability)

def field_pulses(n, field=None, timestep=None):
    """Matched 16 ps rectangular pulses and 10 ps recovery at 4 T, zero temperature."""
    L = TriangularLattice(n, n, True)
    traces = []
    with state.State(quiet=True) as p:
        configure(p, n, n, True, MAT, 4)
        spins = system.get_spin_directions(p)
        spins[:] = seed(n, 1/3).reshape(-1, 3) @ ROT.T
        simulation.start(p, simulation.METHOD_LLG, simulation.SOLVER_LBFGS_OSO,
                         n_iterations=4000, n_iterations_log=4000)
        initial = spins.copy()
        assert abs(L.charge((initial @ ROT).reshape(n, n, 3))+1) < 1e-8
        llg.set_direct_minimization(p, False)
        llg.set_damping(p, 0.1)
        llg.set_temperature(p, 0)
        llg.set_stt(p, False, 0, [0, 1, 0])
        llg.set_convergence(p, 0.0)  # Integrate the stated time window.
        for B in ((field,) if field is not None else (4.0, 6.0, 8.0, 9.0)):
            for dt in ((timestep,) if timestep is not None else (.002, .001, .0005)):
                if B == 4 and dt != .002:
                    continue
                spins[:] = initial
                llg.set_timestep(p, dt)  # ps, per Spirit's C API.
                rows = []
                for stim, count in ((B, 80), (4, 50)):
                    hamiltonian.set_field(p, stim, [0, 0, 1])
                    for _ in range(count):
                        a = (spins @ ROT).reshape(n, n, 3)
                        e = L.energy_gradient(a, MAT, stim)[0].total_mev
                        rows.append([round(len(rows)*.2, 6), stim, L.charge(a),
                                     round(e + n*n*(3*MAT.exchange_mev + MAT.anisotropy_mev
                                                    + MAT.moment_bohr*.0578838*stim), 9),
                                     float(a[:, :, 2].min()),
                                     float(np.max(abs(np.linalg.norm(a, axis=-1)-1)))])
                        steps = round(.2/dt)
                        run = simulation.start(p, simulation.METHOD_LLG, simulation.SOLVER_SIB,
                                               n_iterations=steps, n_iterations_log=steps)
                        if run.total_iterations != steps:
                            raise AssertionError((dt, steps, run.total_iterations))
                a = (spins @ ROT).reshape(n,n,3)
                q = L.charge(a)
                retained = abs(q+1) < 1e-5
                lost = abs(q) < 1e-5 and a[:, :, 2].min() > 0.99
                cross = [[left[0], right[0]] for left, right in zip(rows, rows[1:])
                         if abs(left[2]-right[2]) > 0.5]
                assert retained or lost
                err = max(row[-1] for row in rows)
                assert err < 1e-8
                max_up = max(right[3]-left[3] for left,right in zip(rows, rows[1:])
                             if left[1] == right[1])
                assert max_up < 1e-5, (B, dt, max_up)
                assert (len(cross) % 2 == 0) == retained, (B, dt, cross, q)
                result = dict(pulse_field_T=B, timestep_ps=dt, final_charge=float(q),
                              final_min_mz=float(a[:, :, 2].min()), charge_jump_bracket_ps=cross,
                              max_positive_energy_increment_meV=max_up, max_spin_norm_error=err,
                              classification="retained" if retained else "lost", trace=rows)
                traces.append(result)
                print(B, dt, result["classification"], cross, flush=True)
    return dict(size=n, temperature_K=0, damping=.1, initial_field_T=4,
                pulse_duration_ps=16, recovery_duration_ps=10,
                trace_columns=["time_ps", "field_T", "Q", "energy_above_uniform_meV",
                               "min_mz", "max_spin_norm_error"], runs=traces)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--size", type=int)
    parser.add_argument("--step", type=float, default=.5)
    parser.add_argument("--cap", type=float, default=35)
    parser.add_argument("--offset", type=float, default=1/3)
    parser.add_argument("--modes", action="store_true", help="Check local Hessian at initial and last retained state.")
    parser.add_argument("--pulses", action="store_true")
    parser.add_argument("--pulse-field", type=float)
    parser.add_argument("--pulse-step", type=float)
    args = parser.parse_args()
    if version.revision != REVISION:
        raise ValueError(f"Expected Spirit {REVISION}, found {version.version_full}")
    results = {"schema_version": 1, "spirit": version.version_full, "material": asdict(MAT),
               "temperature_K": 0, "checks": compare()}
    if args.pulses:
        results["field_pulses"] = field_pulses(args.size or 64, args.pulse_field, args.pulse_step)
    elif args.size:
        results["continuation"] = continuation(args.size, args.step, args.cap, args.offset, args.modes)
    args.out.write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
