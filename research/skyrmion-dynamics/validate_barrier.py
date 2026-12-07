"""Independently audit the saddle, downhill endpoints and charge of a Spirit band."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from spirit import hamiltonian, simulation, state, system

from barrier_gate import unit
from field_gate import MAT, ROT, configure, tangent, tangent_modes
from src.atomistic import TriangularLattice


def angle(a, b):
    return np.arctan2(np.linalg.norm(np.cross(a, b), axis=-1), (a*b).sum(axis=-1))


def slerp(a, b, t, th):
    den = np.sinc(th / np.pi)
    if den.min() < 1e-6:
        raise ValueError("An antipodal spin makes the image interpolation ambiguous")
    return unit((1-t)*np.sinc((1-t)*th/np.pi)[..., None]/den[..., None]*a +
                t*np.sinc(t*th/np.pi)[..., None]/den[..., None]*b)


def triangle_terms(a):
    x, y, z = np.moveaxis(a, -2, 0)
    return ((x*np.cross(y, z)).sum(axis=-1),
            1+(x*y+y*z+z*x).sum(axis=-1))


def topology(L, a, th):
    arc = np.r_[0, np.cumsum(np.linalg.norm(th.reshape(len(th), -1), axis=-1))]
    events = []
    mask = L.triangles
    # Exclude a triangle throughout a band segment if its denominator is provably
    # positive. Each dot changes by at most the sum of the two spin angular shifts.
    for i in range(len(th)):
        a0 = a[i].reshape(-1, 3)[mask]
        a1 = a[i+1].reshape(-1, 3)[mask]
        ang = th[i].ravel()[mask]
        _, den = triangle_terms(a0)
        maybe = den <= 2*ang.sum(axis=-1) + 1e-12
        if not np.any(maybe):
            continue
        mask2 = mask[maybe]
        a0, a1, ang = a0[maybe], a1[maybe], ang[maybe]
        last, _ = triangle_terms(a0)
        grid = np.linspace(0, 1, 65)
        for t0, t in zip(grid, grid[1:]):
            num, _ = triangle_terms(slerp(a0, a1, t, ang))
            for j in np.flatnonzero(np.signbit(num) != np.signbit(last)):
                def terms(u):
                    return triangle_terms(slerp(a0[j], a1[j], u, ang[j]))
                u = brentq(lambda v: terms(v)[0], t0, t, xtol=1e-13)
                denominator = float(terms(u)[1])
                if denominator >= 0:
                    continue
                events.append(dict(image_before=i, geodesic_fraction=u, denominator=denominator,
                                   path_fraction=float(((1-u)*arc[i]+u*arc[i+1])/arc[-1]),
                                   triangle_ji=[[int(x//L.nx), int(x % L.nx)] for x in mask2[j]]))
            last = num
    return arc/arc[-1], events


def validate(path, audit_geodesics=True):
    metadata = json.loads(path.with_suffix('.json').read_text())
    a = np.load(path.with_suffix('.npz'))["spins"]
    B = metadata["B_T"]
    periodic = metadata["route"] == "periodic"
    _, ny, nx, _ = a.shape
    L = TriangularLattice(nx, ny, (True, periodic))
    k = metadata["image_climbing"]
    if np.argmax([r["E_minus_metastable_meV"] for r in metadata["rows"]]) != k:
        raise ValueError("Climbing image is not the highest image.")
    saddle = a[k]
    w, modes = tangent_modes(L, saddle, B, k=3)
    _, g = L.energy_gradient(saddle, MAT, B)
    residual = float(np.linalg.norm(tangent(saddle, g), axis=-1).max())
    v = modes[..., 0]
    E = lambda m: L.energy_gradient(m, MAT, B)[0].total_mev
    eps = .01
    curvature = (E(unit(saddle+eps*v))+E(unit(saddle-eps*v))-2*E(saddle))/eps**2
    if abs(w[0]-curvature) > 2e-3:
        raise ValueError("Hessian failed its finite-difference check.")
    w_sk, _ = tangent_modes(L, a[0], B, k=2)
    w_bg, _ = tangent_modes(L, a[-1], B, k=1)
    assert max(np.max(np.abs(np.linalg.norm(a, axis=-1)-1)), 0.) < 1e-9

    endpoints = []
    with state.State(quiet=True) as p:
        configure(p, nx, ny, periodic, MAT, B)
        hamiltonian.set_boundary_conditions(p, [True, periodic, False])
        spins = system.get_spin_directions(p)
        for sign in (-1, 1):
            m = unit(saddle+sign*.08*v)
            assert E(m) < E(saddle)
            spins[:] = m.reshape(-1, 3) @ ROT.T
            simulation.start(p, simulation.METHOD_LLG, simulation.SOLVER_LBFGS_OSO,
                             n_iterations=20000, n_iterations_log=20000)
            m = (spins @ ROT).reshape(ny, nx, 3)
            en, g = L.energy_gradient(m, MAT, B)
            endpoints.append(dict(E_minus_metastable_meV=en.total_mev-E(a[0]),
                                  Q=L.charge(m), min_mz=float(m[..., 2].min()),
                                  max_tangent_meV=float(np.linalg.norm(tangent(m, g), axis=-1).max())))

    angles = angle(a[:-1], a[1:])
    arc = np.r_[0, np.cumsum(np.linalg.norm(angles.reshape(len(angles), -1), axis=-1))]
    arc /= arc[-1]
    branches = None
    if audit_geodesics:
        arc, branches = topology(L, a, angles)
    for x, t in zip(metadata["rows"], arc):
        x["path_fraction"] = float(t)
    metadata.update(
        saddle_lowest_eigenvalues_meV=w.tolist(),
        saddle_numerical_unstable_curvature_meV=float(curvature),
        saddle_max_residual_meV=residual,
        metastable_lowest_eigenvalues_meV=w_sk.tolist(),
        background_lowest_eigenvalue_meV=float(w_bg[0]),
        downhill=endpoints,
        sampled_geodesic_charge_branch_crossings=branches,
    )
    path.with_suffix('.audit.json').write_text(json.dumps(metadata, allow_nan=False, indent=2)+"\n")
    print(path.name, "spectrum", w, "min", w_sk, w_bg, "residual", residual,
          "downhill", endpoints, "charge cuts", branches, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path)
    p.add_argument("--skip-geodesic-audit", action="store_true")
    args = p.parse_args()
    validate(args.path, not args.skip_geodesic_audit)
