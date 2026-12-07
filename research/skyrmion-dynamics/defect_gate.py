"""Test a local anisotropy patch against clean, periodic controls."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

from src.atomistic import Material, MU_B_MEV_PER_T, TriangularLattice

MAT = Material()
EVIDENCE_LIMIT = 7e-6  # meV: largest residual over projected site gradients


def normalize(s):
    return s / np.linalg.norm(s, axis=-1, keepdims=True)


def energy_gradient(lattice, spins, field_t, delta_k):
    """Add the excess site anisotropy relative to the saturated reference."""
    # Evaluate differences in forms free from cancellation near the uniform
    # state. Linear DMI terms telescope only on this fully periodic lattice.
    assert lattice.periodic is True
    _, g = lattice.energy_gradient(spins, MAT, field_t)
    z = spins[..., 2]
    g[..., 2] -= 2*delta_k*z
    dev = (spins - [0., 0., 1.]).reshape(-1, 3)
    energy = np.sum((MAT.anisotropy_mev+delta_k)*np.sum(spins[..., :2]**2, axis=-1))
    energy += .5*MAT.moment_bohr*MU_B_MEV_PER_T*field_t*np.sum(dev**2)
    for start, end, direction in lattice.bonds:
        a, b = dev[start], dev[end]
        energy += .5*MAT.exchange_mev*np.sum((a-b)**2)
        energy -= MAT.dmi_mev*np.sum(np.cross(a, b)*direction)
    return float(energy), g


def coordinates(n, center, image_range=1):
    """Shortest physical displacement over periodic triangular images."""
    row, col = np.indices((n, n), dtype=float)
    di, dj = col-center[0] % n, row-center[1] % n
    best = np.full((n, n), np.inf)
    px, py = np.empty_like(di), np.empty_like(dj)
    for si in range(-image_range, image_range+1):
        for sj in range(-image_range, image_range+1):
            x = di+n*si+0.5*(dj+n*sj)
            y = np.sqrt(3)/2*(dj+n*sj)
            r2 = x*x+y*y
            update = r2 < best
            best[update] = r2[update]
            px[update], py[update] = x[update], y[update]
    return MAT.spacing_nm*px, MAT.spacing_nm*py


def patch(n, center, amplitude, sigma_nm):
    x, y = coordinates(n, center)
    return amplitude*np.exp(-0.5*(x*x+y*y)/sigma_nm**2)


def neel_seed(n, center):
    x, y = coordinates(n, center)
    r = np.hypot(x, y)
    th = np.pi*np.clip((10*MAT.spacing_nm-r)/(9*MAT.spacing_nm), 0, 1)
    r = np.maximum(r, 1e-14)
    return normalize(np.stack((-np.sin(th)*x/r, -np.sin(th)*y/r, np.cos(th)), axis=-1))


def chart(p, anchor, axes):
    """Inverse stereographic map and common denominator (site-wise)."""
    p2 = np.sum(p*p, axis=-1, keepdims=True)
    d = 1+p2
    return ((1-p2)*anchor+2*np.einsum("...kj,...j->...k", axes, p))/d, d


def relax(lattice, initial, field_t, delta_k):
    # Recenter if the line search hits the precision of the large total energy.
    anchor = initial
    steps = 0
    for _ in range(5):
        ex = normalize(np.cross(anchor, np.eye(3)[np.argmin(np.abs(anchor), axis=-1)]))
        axes = np.stack((ex, np.cross(anchor, ex)), axis=-1)
        offset = energy_gradient(lattice, anchor, field_t, delta_k)[0]
        shape = (*anchor.shape[:-1], 2)

        def objective(flat):
            p = flat.reshape(shape)
            s, d = chart(p, anchor, axes)
            e, g = energy_gradient(lattice, s, field_t, delta_k)
            gcoord = np.einsum("...kj,...k->...j", axes, g)
            gcoord -= np.sum(g*(s+anchor), axis=-1, keepdims=True)*p
            return e-offset, (2*gcoord/d).ravel()

        run = minimize(objective, np.zeros(np.prod(shape)), jac=True, method="L-BFGS-B",
                       options=dict(maxiter=2000, maxcor=18, maxls=60, ftol=1e-16, gtol=2e-7))
        anchor = chart(run.x.reshape(shape), anchor, axes)[0]
        steps += run.nit
        e, g = energy_gradient(lattice, anchor, field_t, delta_k)
        residual = np.linalg.norm(g-np.sum(anchor*g, axis=-1, keepdims=True)*anchor, axis=-1).max()
        if residual < EVIDENCE_LIMIT:
            break
    return anchor, float(e), float(residual), steps


def readout(lattice, s, e, f, nsteps, field_t, center):
    w = np.maximum(0, -s[..., 2])
    d = None
    if w.sum():
        # Periodic circular centers in primitive coordinates; use the shortest
        # physical displacement, even if the texture straddles a seam.
        n = lattice.nx
        j, i = np.indices(w.shape)
        means = [np.angle(np.sum(w*np.exp(2j*np.pi*p/n)))*n/(2*np.pi) % n for p in (i, j)]
        di, dj = np.array(means) - center
        d = float(MAT.spacing_nm*min(np.hypot(di+n*u+(dj+n*v)/2, np.sqrt(3)*(dj+n*v)/2)
                               for u in (-1, 0, 1) for v in (-1, 0, 1)))
    q = lattice.charge(s)
    min_z = float(s[..., 2].min())
    kind = "unresolved"
    if f < EVIDENCE_LIMIT:
        if abs(q+1) < 1e-6 and d is not None:
            kind = "retained"
        elif abs(q) < 1e-6 and min_z > .99999:
            kind = "uniform"
        else:
            kind = "other"
    return dict(B_T=field_t, Q=q, min_sz=min_z, core_offset_nm=d, result=kind,
                E_meV=e, max_tangent_residual_meV=f, iterations=nsteps)


def lowest_modes(lattice, s, delta_k, field):
    """Return lowest tangent Hessian modes and verify against finite differences."""
    m = s.reshape(-1, 3)
    _, gradient = energy_gradient(lattice, s, field, delta_k)
    p = normalize(np.cross(m, np.eye(3)[np.argmin(np.abs(m), axis=1)]))
    U = np.stack((p, np.cross(m, p)), axis=-1)
    radial = np.sum(gradient.reshape(-1, 3)*m, axis=-1)
    k = np.broadcast_to(MAT.anisotropy_mev+delta_k, s.shape[:-1]).ravel()
    diagonal = -radial[:, None, None]*np.eye(2)-2*k[:, None, None]*U[:, 2, :, None]*U[:, 2, None, :]
    ii, jj, vals = [], [], []

    def add(l, r, block):
        ii.append(np.broadcast_to(2*l[:, None, None]+np.arange(2)[None, :, None], block.shape).ravel())
        jj.append(np.broadcast_to(2*r[:, None, None]+np.arange(2)[None, None, :], block.shape).ravel())
        vals.append(block.ravel())

    sites = np.arange(len(m))
    add(sites, sites, diagonal)
    for l, r, d in lattice.bonds:
        cross_operator = np.cross(d, np.eye(3)).T
        c = -MAT.exchange_mev*np.eye(3)+MAT.dmi_mev*cross_operator
        b = U[l].transpose(0, 2, 1)@c@U[r]
        add(l, r, b)
        add(r, l, b.transpose(0, 2, 1))

    h = coo_matrix((np.concatenate(vals), (np.concatenate(ii), np.concatenate(jj))),
                   shape=(2*len(m),)*2).tocsr()
    e, u = eigsh(h, k=3, which="SA", tol=1e-9, v0=np.random.default_rng(191).normal(size=h.shape[0]))
    diff = []
    translation = np.stack([(np.roll(s, 1, axis=a)-np.roll(s, -1, axis=a))*.5
                            for a in (0, 1)], axis=-1)
    local = np.einsum("nki,nkj->nij", U, translation.reshape(-1, 3, 2)).reshape(-1, 2)
    qr, _ = np.linalg.qr(local)
    overlap = np.linalg.norm(qr.T@u, axis=0)
    reference = energy_gradient(lattice, s, field, delta_k)[0]
    eps = .003
    for j in range(len(e)):
        v = np.einsum("ijk,ik->ij", U, u[:, j].reshape(-1, 2)).reshape(s.shape)
        finite = sum(energy_gradient(lattice, normalize(s+sign*eps*v), field, delta_k)[0]
                     for sign in (-1, 1))
        diff.append(abs((finite-2*reference)/(eps*eps)-e[j]))
    assert max(diff) < 1e-4, diff
    return dict(lowest_eigenvalues_meV=e.tolist(), max_curvature_error_meV=max(diff),
                translation_subspace_overlap=overlap.tolist())


def continuation(lattice, s, delta_k, center, field_step):
    def one(field, initial):
        a, e, f, steps = relax(lattice, initial, field, delta_k)
        return a, readout(lattice, a, e, f, steps, field, center)

    low, rows = 4., []
    for field in np.arange(4+field_step, 10.01, field_step):
        a, row = one(float(field), s)
        rows.append(row)
        print("continuation", row, flush=True)
        if row["result"] == "uniform":
            high = float(field)
            break
        if row["result"] != "retained":
            return dict(status="unresolved", scan=rows)
        low, s = float(field), a
    else:
        return dict(status="retained_to_scan_limit", scan=rows)

    while high-low > .05:
        field = (high+low)/2
        a, row = one(field, s)
        rows.append(row)
        if row["result"] == "uniform":
            high = field
        elif row["result"] == "retained":
            low, s = field, a
        else:
            return dict(status="unresolved", scan=rows)
    return dict(status="bracketed", bracket_T=[low, high], scan=rows,
                last_retained_hessian=lowest_modes(lattice, s, delta_k, low))


def experiment(n, amplitudes, sigma, scan, field_step, shifts):
    center = (n//2+1/3, n//2+1/3)
    L = TriangularLattice(n, n, True)
    z = np.zeros((n, n, 3))
    z[..., 2] = 1
    clean, e0, f0, steps = relax(L, neel_seed(n, center), 4., 0.)
    assert readout(L, clean, e0, f0, steps, 4., center)["result"] == "retained"
    uniform_e = energy_gradient(L, z, 4., 0.)[0]
    distances = np.arange(0, n//2, 1)
    result = []
    for amp in amplitudes:
        k = patch(n, center, amp, sigma)
        assert energy_gradient(L, z, 4., k)[0] == uniform_e
        # The rigid scan translates a periodic relaxed clean texture and only
        # evaluates the perturbation; no interpolation or barrier inference.
        rigid = [float(np.sum(k*(1-np.roll(clean[..., 2], int(d), axis=1)**2)))
                 for d in distances]
        rows = []
        starts = shifts if amp <= 0 else (0,)
        for d in starts:
            a, e, f, steps = relax(L, np.roll(clean, d, axis=1), 4., k)
            row = readout(L, a, e, f, steps, 4., center)
            rows.append(dict(initial_shift_nm=d*MAT.spacing_nm, excess_vs_clean_skyrmion_meV=e-e0,
                             **row))
            print(n, amp, rows[-1], flush=True)
        near, *_ = relax(L, clean, 4., k)
        row = dict(delta_K_peak_meV=amp, rigid_excess_meV=rigid, relaxed=rows,
                   centered_hessian=lowest_modes(L, near, k, 4.))
        if scan and rows[0]["result"] == "retained":
            eigenvalue = row["centered_hessian"]["lowest_eigenvalues_meV"][0]
            row["field_continuation"] = (continuation(L, near, k, center, field_step)
                                         if eigenvalue > -1e-5 else
                                         dict(status="centered_seed_is_unstable"))
        result.append(row)
    return dict(size=n, periodic="both", defect_center_ij=center, spacing_nm=MAT.spacing_nm,
                field_T=4., sigma_nm=sigma, coarse_field_step_T=field_step, residual_limit_meV=EVIDENCE_LIMIT,
                clean_excitation_meV=e0-uniform_e, translation_nm=(distances*MAT.spacing_nm).tolist(),
                cases=result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--size", type=int, default=48)
    p.add_argument("--sigma-nm", type=float, default=.85)
    p.add_argument("--amplitudes", type=float, nargs="+", default=[0., -.25, .25])
    p.add_argument("--scan", action="store_true")
    p.add_argument("--shift-sites", type=int, nargs="+", default=[0, 4, 9])
    p.add_argument("--field-step", type=float, default=.5, choices=[.25, .5])
    a = p.parse_args()
    if a.size < 24 or a.sigma_nm <= 0 or not all(0 <= d < a.size//2 for d in a.shift_sites):
        p.error("Require size >= 24, positive sigma and shifts less than half a period.")
    if a.shift_sites[0] != 0:
        p.error("Start the initial-shift list at 0 to audit the centered state.")
    result = experiment(a.size, a.amplitudes, a.sigma_nm, a.scan, a.field_step, a.shift_sites)
    a.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
