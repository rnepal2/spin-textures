"""Nondimensional continuum equilibrium reference checks for Güngördü et al.

These are exact uniform/zero-field checks and restricted 1-D candidates, not
the relaxed two-dimensional equilibrium phase maps and not atomistic barriers.
"""
import argparse
from dataclasses import asdict, dataclass
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson, quad
from scipy.optimize import brentq, minimize_scalar

TAU = 2*np.pi
DOI = "10.1103/PhysRevB.93.064428"


def tensor(kind):
    """First two columns of the paper's normalized DMI tensor, Eq. (3)."""
    if kind == "rashba":
        return np.array([[0., 1.], [-1., 0.], [0., 0.]])
    if kind == "dresselhaus":
        return np.array([[0., -1.], [-1., 0.], [0., 0.]])
    if kind == "mixed_5_to_1":
        return (5*tensor("rashba")+tensor("dresselhaus"))/np.sqrt(26)
    if kind == "tilted_atan_0p1":
        s, c = np.sin(np.arctan(.1)), np.cos(np.arctan(.1))
        return np.array([[0., c], [-c, 0.], [s, 0.]])
    raise ValueError(f"Unknown DMI tensor: {kind}")


def uniform(a, h):
    """Uniform minimizer with Eq. (3)'s +h*n_z and +a*n_z² signs."""
    if h < 0:
        raise ValueError("The reference slices use h >= 0.")
    z = -min(1., h/(2*a)) if a > 0 else -1.
    return {"mean_nz": z, "energy": a*z*z+h*z, "tilted": -1 < z <= 0}


def helix_zero(t):
    """At a=h=0 the Fourier lower bound is attained by a circular helix."""
    u, singular, vt = np.linalg.svd(t, full_matrices=False)
    strength = float(singular[0])
    return {"energy": -.5*strength**2, "pitch": float(TAU/strength),
            "axis": u[:,0].tolist(), "direction": vt[0].tolist(),
            "dmi_strength": strength}


@dataclass
class Cycloid:
    energy: float
    pitch: float | None
    isolated_turn_excess: float
    branch: str
    pressure: float


def cycloid(a, h, strength):
    """Optimal monotonically winding coplanar one-turn cycloid, allowing pitch.

    For z = -cos(phi), U = a*z² + h*z - f_FM. Then
    f-f_FM = mean(0.5*phi'² + U - strength*phi').
    A winding branch beats FM iff integral(sqrt(2*U)) < 2*pi*strength.
    """
    if strength < 0:
        raise ValueError("Choose winding orientation before passing strength.")
    fm = uniform(a,h)
    z0 = fm["mean_nz"]
    breaks = [float(np.arccos(-z0)), float(TAU-np.arccos(-z0))] if -1 < z0 < 1 else None

    def potential(phi):
        dz = -np.cos(phi)-z0
        return max(0., dz*(a*dz+2*a*z0+h))

    def action(c):
        return quad(lambda phi: np.sqrt(2*(potential(phi)+c)),
                    0, TAU, points=breaks, epsabs=1e-11, epsrel=1e-11)[0]

    excess = float(action(0.)-TAU*strength)
    if excess >= -1e-11:
        return Cycloid(fm["energy"],None,excess,"no_finite_pitch_beats_uniform",0.)
    high = max(1., strength**2)
    while action(high) < TAU*strength:
        high *= 2.
    c = float(brentq(lambda c: action(c)-TAU*strength,0.,high,xtol=1e-14))
    pitch = quad(lambda phi: 1./np.sqrt(2*(potential(phi)+c)), 0, TAU,
                 points=breaks,epsabs=1e-10,epsrel=1e-10)[0]
    return Cycloid(fm["energy"]-c,pitch,excess,"finite_pitch_winding",c)


def cone_x(a, h, d):
    """Variational x-propagating circular cone (constant cone angle).

    Axis of rotation lies in yz. Pitch is optimized exactly for fixed axis;
    amplitude has a bounded quadratic optimum. The remaining angle search
    is bracketed by a dense scout and refined, not a full spin relaxation.
    """
    def candidate(psi):
        normal = np.array([0.,np.sin(psi),np.cos(psi)])
        uz, d0 = normal[-1], float(np.dot(d,normal))
        C0 = -.5*d0*d0+.5*a*(1-uz*uz)
        C2 = a*uz*uz-C0
        choices = [-1.,1.]
        if C2 > 0:
            choices.append(float(np.clip(-h*uz/(2*C2),-1,1)))
        energy, m = min((C0+h*q*uz+C2*q*q,q) for q in choices)
        return {"energy":float(energy), "axis":normal.tolist(), "cone_projection":m,
                "signed_wave_number":-d0, "pitch":float(TAU/abs(d0)) if abs(d0) > 1e-10 and abs(m) < 1-1e-10 else None,
                "mean_nz":float(m*uz)}

    grid = np.linspace(0,2*np.pi,721)
    values = [candidate(psi) for psi in grid]
    best = min(values,key=lambda row:row["energy"])
    for i in range(1,len(grid)-1):
        if (values[i]["energy"] < min(values[i-1]["energy"],values[i+1]["energy"])):
            sol = minimize_scalar(lambda angle:candidate(angle)["energy"],
                                  bounds=(grid[i-1],grid[i+1]),method="bounded",
                                  options={"xatol":1e-13})
            best = min(best,candidate(sol.x),key=lambda row:row["energy"])
    return best


def periodic_energy(n, a, h, t, lengths):
    """Independent Fourier evaluation of the cell's mean Eq. (3) density."""
    ny,nx,_ = n.shape
    x, y = lengths
    if not np.allclose(np.linalg.norm(n,axis=-1),1,atol=1e-10,rtol=0):
        raise ValueError("Unit spin field required.")
    wave = (TAU*np.fft.fftfreq(nx,d=x/nx),TAU*np.fft.fftfreq(ny,d=y/ny))
    energy = a*n[...,2]**2+h*n[...,2]
    for i, axis in enumerate((1,0)):
        shape = (1,nx,1) if i == 0 else (ny,1,1)
        dn = np.fft.ifft(1j*wave[i].reshape(shape)*np.fft.fft(n,axis=axis),axis=axis).real
        energy += .5*np.sum(dn**2,axis=-1) + np.cross(n,dn)@t[:,i]
    return float(np.mean(energy))


def cone_profile(info, nx=128):
    m = info["cone_projection"]
    normal = np.array(info["axis"])
    u = np.array([1.,0.,0.])
    v = np.cross(normal,u)
    phi = np.sign(info["signed_wave_number"])*TAU*np.arange(nx)/nx
    return (m*normal+np.sqrt(1-m*m)*(np.cos(phi)[:,None]*u+np.sin(phi)[:,None]*v))[None,:,:]


def cycloid_spectral_check(a, h, t, axis, candidate):
    """Rebuild the ODE orbit on a uniform grid; check with Eq. (3) FFT energy."""
    if candidate.pitch is None:
        return None
    fm = uniform(a,h)
    z0 = fm["mean_nz"]
    phi = np.linspace(0,TAU,16385)
    dz = -np.cos(phi)-z0
    pv = np.maximum(0.,dz*(a*dz+2*a*z0+h))
    x = cumulative_simpson(1/np.sqrt(2*(pv+candidate.pressure)),x=phi,initial=0.)
    # n=-cos(phi) z + sin(phi) e where z × e points along DMI.
    d_hat = t[:,axis]/np.linalg.norm(t[:,axis])
    e = np.cross(d_hat,[0.,0.,1.])
    checks = {}
    for n in (64,128,256):
        phi_sample = np.interp(np.arange(n)*x[-1]/n,x,phi)
        spin = -np.cos(phi_sample)[:,None]*np.array([0.,0.,1.])+np.sin(phi_sample)[:,None]*e
        coords = (x[-1],1.) if axis == 0 else (1.,x[-1])
        grid = spin[None,:,:] if axis == 0 else spin[:,None,:]
        checks[str(n)] = periodic_energy(grid,a,h,t,coords)
    return {"pitch_rebuilt":float(x[-1]),"density_at_grid_size":checks}


def reference():
    results = {}
    for key in ("rashba","dresselhaus","mixed_5_to_1","tilted_atan_0p1"):
        t = tensor(key)
        tilted = t[2,0] != 0
        turning_axis = 1 if tilted else 0
        values = []
        for a,h in ((0.,0.),(0.,.4),(0.,.6),(0.,.7),(.4,1.2),(.6,1.3),(1.5,1.0),(1.5,1.4),(1.3,1.5)):
            sc = cone_x(a,h,t[:,0])
            checked = None
            if sc["pitch"] is not None:
                checked = periodic_energy(cone_profile(sc),a,h,t,(sc["pitch"],1.))
            ay = cycloid(a,h,np.linalg.norm(t[:,turning_axis]))
            values.append({"A_sJ_over_D_squared":a,"HJ_over_D_squared":h,
                           "uniform":uniform(a,h),
                           "coplanar_cycloid":asdict(ay),
                           "coplanar_spectral_check":cycloid_spectral_check(a,h,t,turning_axis,ay),
                           "cone_x_variational":sc,
                           "cone_x_spectral_check":checked})
        results[key] = {"dmi_tensor":t.tolist(),"cycloid_spatial_axis":("y" if tilted else "x"),
                        "zero_a_h_exact":helix_zero(t),"slice_samples":values}
    return {"schema_version":1,"source":DOI,"status":"restricted_equilibrium_benchmark_not_phase_diagram",
            "coordinates":"r in J/D; f in D^2/J; a=A_s*J/D^2; h=H*J/D^2",
            "models":results}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    result = reference()
    compact = json.dumps(result, separators=(",", ":"), allow_nan=False)
    args.output.write_text(compact + "\n")
