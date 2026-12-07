"""Matched-field geodesic NEB witnesses for a triangular monolayer."""
import argparse
import json
from pathlib import Path

import numpy as np
from spirit import chain, hamiltonian, simulation, state, system, transition, version
from spirit.parameters import gneb

from field_gate import MAT, REVISION, ROT, configure, tangent
from src.atomistic import TriangularLattice


def unit(a):
    return a / np.linalg.norm(a, axis=-1, keepdims=True)


def texture(nx, ny, ci, cj, radius=9):
    j, i = np.indices((ny, nx))
    y = (j - cj) * np.sqrt(3) / 2
    x = (i - ci + (j - cj) / 2 + nx / 2) % nx - nx / 2
    r = np.hypot(x, y)
    theta = np.pi * np.clip((radius - r) / (radius - 1), 0, 1)
    return np.stack((-np.sin(theta) * x / np.maximum(r, 1e-12),
                     -np.sin(theta) * y / np.maximum(r, 1e-12), np.cos(theta)), axis=-1)


def on_background(a, bg):
    # Rodrigues' formula for the minimum rotation taking +z to bg at each site.
    v = np.cross([0., 0., 1.], bg)
    vw = np.cross(v, a)
    return unit(a + vw + np.cross(v, vw) / (1 + bg[..., 2:3]))


def run(nx, ny, field, images, route, iterations, out, restart=None):
    if version.revision != REVISION:
        raise ValueError(f"Expected Spirit {REVISION}, found {version.version_full}")
    # "strip_bulk" and "edge" share the same geometry, Hamiltonian, and endpoints.
    periodic = route == "periodic"
    L = TriangularLattice(nx, ny, (True, periodic))
    cj = (ny - 1) / 2
    ci = nx // 2 + 1/3
    z = np.zeros((ny, nx, 3))
    z[..., 2] = 1
    with state.State(quiet=True) as p:
        configure(p, nx, ny, periodic, MAT, field)
        hamiltonian.set_boundary_conditions(p, [True, periodic, False])

        def put(a, idx):
            system.get_spin_directions(p, idx)[:] = a.reshape(-1, 3) @ ROT.T
            system.update_data(p, idx)

        def get(idx):
            return (system.get_spin_directions(p, idx).copy() @ ROT).reshape(ny, nx, 3)

        def relax(a):
            put(a, 0)
            simulation.start(p, simulation.METHOD_LLG, simulation.SOLVER_LBFGS_OSO,
                             n_iterations=16000, n_iterations_log=16000, idx_image=0)
            return get(0)

        def assess(a):
            en, g = L.energy_gradient(a, MAT, field)
            f = np.linalg.norm(tangent(a, g), axis=-1)
            return en.total_mev, L.charge(a), float(f.max())

        bg = relax(z)
        sk = relax(on_background(texture(nx, ny, ci, cj), bg))
        bg_e, bg_q, bg_f = assess(bg)
        sk_e, sk_q, sk_f = assess(sk)
        if not (abs(sk_q-bg_q+1) < .01 and bg[..., 2].min() > .4 and
                max(bg_f, sk_f) < 2e-6 and
                0 < sk_e-bg_e and abs(sk_e-system.get_energy(p, 0)) < .01):
            raise ValueError((route, bg_q, bg_f, sk_q, sk_f, sk_e-bg_e))

        chain.image_to_clipboard(p, 0)
        chain.set_length(p, images)
        for k in range(images):
            gneb.set_output_general(p, any=False, idx_image=k)
            gneb.set_convergence(p, 3e-6, idx_image=k)
            gneb.set_spring_force(p, spring_constant=1, idx_image=k)
        put(sk, 0)
        put(bg, images-1)
        if restart:
            prev = np.load(restart)["spins"]
            if prev.shape != (images, ny, nx, 3):
                raise ValueError("Restart has the wrong geometry or image count")
            for k in range(1, images-1):
                put(prev[k], k)
        elif route == "edge":
            for k, t in enumerate(np.linspace(0, 1, images)[1:-1], 1):
                col = ci + t*(cj+12)/2
                row = cj - t*(cj+12)
                put(on_background(texture(nx, ny, col, row), bg), k)
        else:
            transition.homogeneous(p, 0, images-1)

        def sweep(n):
            chain.update_data(p)
            r = simulation.start(p, simulation.METHOD_GNEB, simulation.SOLVER_LBFGS_OSO,
                                 n_iterations=n, n_iterations_log=n)
            a = np.array([get(k) for k in range(images)])
            rows = [assess(a[k]) for k in range(images)]
            print(route, nx, ny, images, field, 'iterations', r.total_iterations,
                  'force', r.max_torque, 'peak', max(x[0]-sk_e for x in rows), flush=True)
            return a, rows, r.total_iterations, float(r.max_torque)

        if not restart:
            a, rows, n, f = sweep(iterations)
            np.savez_compressed(str(out)+".normal.npz", spins=a)
        else:
            rows = [assess(get(k)) for k in range(images)]
        k = int(np.argmax([x[0] for x in rows]))
        if k in (0, images-1):
            raise ValueError("No barrier along sampled path")
        gneb.set_climbing_falling(p, gneb.IMAGE_CLIMBING, idx_image=k)
        a, rows, n, f = sweep(iterations)
        np.savez_compressed(str(out)+".npz", spins=a)
        out.with_suffix(".json").write_text(json.dumps(dict(
            route=route, nx=nx, ny=ny, B_T=field, images=images, image_climbing=k,
            iterations_final=n, band_force_reported_meV=f, engine_revision=REVISION,
            rows=[dict(E_minus_metastable_meV=e-sk_e, Q=q, max_tangent_meV=r) for e, q, r in rows],
        ), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--nx", type=int, default=32)
    p.add_argument("--ny", type=int, default=24)
    p.add_argument("--images", type=int, default=17)
    p.add_argument("--field", type=float, default=4.)
    p.add_argument("--iterations", type=int, default=3000)
    p.add_argument("--route", choices=["edge", "strip_bulk", "periodic"], required=True)
    p.add_argument("--restart", type=Path)
    run(**vars(p.parse_args()))
