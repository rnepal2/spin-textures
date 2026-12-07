"""Continue the two validated GNEB saddles in field, with independent basin tests."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import spsolve
from spirit import hamiltonian, simulation, state, system, version

from barrier_gate import unit
from field_gate import MAT, REVISION, ROT, configure, tangent, tangent_hessian, tangent_modes
from src.atomistic import TriangularLattice


def energy_force(lattice, a, field):
    e, g = lattice.energy_gradient(a, MAT, field)
    return e.total_mev, tangent(a, g)


def stationary(lattice, initial, field, reflect=None):
    """Solve for zero *tangent force*, not minimum energy, on product spheres."""
    a = initial.copy() if reflect is None else unit(initial + reflect(initial))
    diagonal = eye(2 * lattice.nx * lattice.ny, format='csr')
    for iteration in range(100):
        _, old = energy_force(lattice, a, field)
        if np.linalg.norm(old, axis=-1).max() < 7e-7:
            return a
        old_norm = np.linalg.norm(old)
        hess, u, g = tangent_hessian(lattice, a, field)
        for shift in (1e-4, 1e-3, 1e-2, .1):
            step = spsolve(hess + shift*diagonal, -g)
            step = np.einsum('nia,na->ni', u, step.reshape(-1, 2)).reshape(a.shape)
            if reflect is not None:
                step = .5*(step+reflect(step))
            length = np.linalg.norm(step, axis=-1).max()
            if not np.isfinite(length):
                continue
            step *= min(1, .15/max(length, 1e-12))
            for j in range(12):
                trial = unit(a + step * .5**j)
                if np.linalg.norm(energy_force(lattice, trial, field)[1]) < old_norm:
                    break
            else:
                continue
            a = trial
            break
        else:
            raise ValueError(f"Stationary solve stalled at {field:g} T, iteration {iteration}")
    raise ValueError(f"Stationary solve exceeded iteration cap at {field:g} T")


def mirror_projections(a):
    # The periodic triangular strip permits x reflection about x = c*a/2.
    ny, nx, _ = a.shape
    j, i = np.indices((ny, nx))
    sign = np.array([-1., 1., 1.])
    def mirror(c):
        return lambda m: sign*m[j, (c-i-j) % nx]
    options = [(np.linalg.norm(a-mirror(c)(a)), c) for c in range(nx)]
    options.sort()
    return [mirror(options[0][1]), mirror(next(c for _, c in options if c % 2 != options[0][1] % 2))]


def test_point(lattice, p, a, B, sk, bg):
    ny, nx, _ = a.shape
    spins = system.get_spin_directions(p)
    w, modes = tangent_modes(lattice, a, B, k=3)
    E, g = energy_force(lattice, a, B)
    E_sk, g_sk = energy_force(lattice, sk, B)
    E_bg, g_bg = energy_force(lattice, bg, B)
    qsk, qbg = lattice.charge(sk), lattice.charge(bg)
    residual = np.linalg.norm(g, axis=-1).max()
    assert w[0] < -.01 and w[1] > -1e-5 and w[2] > .005
    assert E > E_sk > E_bg
    assert max(residual, np.linalg.norm(g_bg, axis=-1).max(),
               np.linalg.norm(g_sk, axis=-1).max()) < 2e-6
    assert abs(qsk+1) < 1e-4 and abs(qbg) < 1e-5
    ends = []
    for sign in (-1, 1):
        seed = unit(a + sign*.08*modes[..., 0])
        assert energy_force(lattice, seed, B)[0] < E
        spins[:] = seed.reshape(-1, 3) @ ROT.T
        simulation.start(p, simulation.METHOD_LLG, simulation.SOLVER_LBFGS_OSO,
                         n_iterations=24000, n_iterations_log=24000)
        b = (spins @ ROT).reshape(ny,nx,3)
        eb, gb = energy_force(lattice, b, B)
        ends.append([lattice.charge(b), eb, np.linalg.norm(gb, axis=-1).max()])
    ends.sort(key=lambda x:x[0])
    for (q, e, f), q0, e0 in zip(ends, (qsk, qbg), (E_sk, E_bg)):
        if abs(q-q0) > 1e-4 or abs(e-e0) > 5e-4 or f > 2e-6:
            raise ValueError(f"Unexpected basin at {B} T: {ends}")
    return dict(barrier_meV=float(E-E_sk), saddle_Q=lattice.charge(a),
                saddle_lowest_eigenvalues_meV=w.tolist(), residual_meV=float(residual),
                downhill=[dict(Q=q, energy_above_start_meV=e-E_sk, residual_meV=f) for q,e,f in ends])


def run(bulk, edge, out, fields):
    if version.revision != REVISION:
        raise ValueError(f"Expected Spirit {REVISION}, found {version.version_full}")
    d, arr = [], []
    for path in (bulk, edge):
        d.append(json.loads(path.with_suffix('.json').read_text()))
        arr.append(np.load(path.with_suffix('.npz'))['spins'])
    for k in ('nx','ny','B_T'):
        assert d[0][k]==d[1][k]
    assert d[0]['route']=='strip_bulk' and d[1]['route']=='edge'
    assert d[0]['B_T']==4
    start, end = arr[0][0], arr[0][-1]
    np.testing.assert_allclose(start, arr[1][0], atol=1e-10)
    np.testing.assert_allclose(end, arr[1][-1], atol=1e-10)
    ny,nx,_=start.shape
    L=TriangularLattice(nx,ny,(True,False))
    paths=[arr[i][d[i]['image_climbing']] for i in range(2)]
    cases, snapshots = [], []
    with state.State(quiet=True) as p:
        configure(p,nx,ny,False,MAT,4)
        hamiltonian.set_boundary_conditions(p,[True,False,False])
        spins=system.get_spin_directions(p)
        status = 'validated'
        for B in fields:
            hamiltonian.set_field(p,B,[0,0,1])

            def relax(v):
                spins[:] = v.reshape(-1,3)@ROT.T
                simulation.start(p,simulation.METHOD_LLG,simulation.SOLVER_LBFGS_OSO,
                                 n_iterations=16000,n_iterations_log=16000)
                return (spins @ ROT).reshape(ny,nx,3)
            try:
                start,end=relax(start),relax(end)
                results, next_paths = [], []
                for route, a in zip(("bulk", "edge"), paths):
                    issues = []
                    # Retain unconstrained solves when possible; exact mirror symmetries
                    # can remove the nearly flat translation drift during edge solves.
                    options = [None] + (mirror_projections(a) if route == "edge" else [])
                    for mirror in options:
                        try:
                            new = stationary(L, a, B, mirror)
                            result = test_point(L, p, new, B, start, end)
                            result['mirror_seed_fallback'] = mirror is not None
                            results.append(result)
                            next_paths.append(new)
                            break
                        except (ValueError, AssertionError) as err:
                            issues.append(str(err) or "stationarity/index check")
                    else:
                        raise ValueError(f"{route}: {issues}")
                paths = next_paths
                w_min, _ = tangent_modes(L, start, B, k=2)
                assert w_min[0] > -1e-5, w_min
                case = dict(B_T=B,bulk=results[0],edge=results[1],
                            minimum_lowest_eigenvalues_meV=w_min.tolist())
                cases.append(case)
                snapshots.append(np.stack([start,*paths,end]))
                print(B,[r['barrier_meV'] for r in results],flush=True)
            except (ValueError, AssertionError) as err:
                print(f"{B:g} T unresolved: {err}",flush=True)
                status = 'truncated_at_unresolved_field'
                break
    np.savez_compressed(out.with_suffix('.npz'),spins=np.array(snapshots))
    out.with_suffix('.json').write_text(json.dumps(dict(
        engine_revision=REVISION,nx=nx,ny=ny,field_T_requested=fields,status=status,cases=cases,
        source_band_images=d[0]['images']),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('bulk',type=Path)
    cli.add_argument('edge',type=Path)
    cli.add_argument('out',type=Path)
    cli.add_argument('--fields',nargs='+',type=float,default=[4,4.5,5,5.25,5.5,5.75,6,6.25,6.5,6.75,7])
    run(**vars(cli.parse_args()))
