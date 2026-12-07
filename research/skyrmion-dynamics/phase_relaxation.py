"""Finite-grid continuum periodic energy candidates; not a global phase map."""
import argparse
import json
from pathlib import Path
import warnings

import numpy as np
from scipy.optimize import minimize

from phase_reference import TAU, tensor, uniform, cycloid


class Cell:
    def __init__(self, n, seed_kind, model="rashba", bounds=(.32,3.)):
        self.n = n
        self.kind = seed_kind
        self.dmi = tensor(model)
        self.x_range = TAU * (2 if seed_kind == "SkX" else 1)
        self.y_range = TAU * (2/np.sqrt(3) if seed_kind == "SkX" else 1)
        self.scale_bounds = bounds
        self.deriv = []
        for size, axis in ((self.x_range,1),(self.y_range,0)):
            k = TAU*np.fft.fftfreq(n, d=size/n)
            if n % 2 == 0:
                k[n//2] = 0
            self.deriv.append((axis,k.reshape((1,n,1) if axis==1 else (n,1,1))))
        self.seed_coordinates = np.meshgrid(np.linspace(0,self.x_range,n,endpoint=False),
                                            np.linspace(0,self.y_range,n,endpoint=False))

    def seed(self, bias):
        X, Y = self.seed_coordinates
        dirs = ((1,0),(-.5,np.sqrt(3)/2),(-.5,-np.sqrt(3)/2)) if self.kind=="SkX" else ((1,0),(0,1))
        spin = np.zeros((self.n,self.n,3))
        spin[...,2] += bias
        for u,v in dirs:
            p = u*X+v*Y
            inplane = np.cross([0.,0.,1.],self.dmi@np.array([u,v]))
            spin += .5*np.sin(p)[...,None]*inplane
            spin[...,2] += np.cos(p)
        return normalize(spin)[0]

    def evaluate(self, spin, a, h, gradient=True):
        n = self.n
        g = np.zeros_like(spin) if gradient else None
        energy = np.mean(a*spin[...,2]**2+h*spin[...,2])
        if gradient:
            g[...,2] = 2*a*spin[...,2]+h
        terms = []
        for i, (axis,k) in enumerate(self.deriv):
            w = np.fft.fft(spin,axis=axis)
            dn = np.fft.ifft(1j*k*w,axis=axis).real
            J = .5*np.mean(np.sum(dn**2,axis=-1))
            dvec = self.dmi[:,i]
            D = np.mean(np.cross(spin,dn)@dvec)
            scale = float(np.clip(-D/(2*J),*self.scale_bounds)) if J > 1e-24 else self.scale_bounds[0]
            energy += J*scale*scale+D*scale
            terms.append({"inverse_scale":scale,"exchange":float(J*scale*scale),
                          "dmi":float(D*scale),"virial":float(2*J*scale*scale+D*scale)})
            if gradient:
                g += scale**2*np.fft.ifft(k*k*w,axis=axis).real + 2*scale*np.cross(dn,dvec)
        return float(energy),g,terms

    def report(self, z, a, h):
        spin = normalize(z.reshape(self.n,self.n,3))[0]
        f,g,terms = self.evaluate(spin,a,h)
        tangent = g-(g*spin).sum(axis=-1,keepdims=True)*spin
        nearest = [np.sum(spin*np.roll(spin,-1,axis=axis),axis=-1) for axis in (0,1)]
        rad = float(np.max(np.arccos(np.clip(nearest,-1,1))))
        return {"energy":f,"max_tangent":float(np.max(np.linalg.norm(tangent,axis=-1))),
                "charge":q_periodic(spin),"mean_nz":float(np.mean(spin[...,2])),
                "max_adjacent_angle_rad":rad,"tail_spectral_power_fraction":relative_tail_power(spin),
                "cell_lengths":[float(r/t["inverse_scale"]) for r,t in zip((self.x_range,self.y_range),terms)],
                "terms":terms}

    def objective(self, z, a, h):
        spin, r = normalize(z.reshape(self.n,self.n,3))
        f,g,_ = self.evaluate(spin,a,h)
        tangent = g-(g*spin).sum(axis=-1,keepdims=True)*spin
        # The small radial gauge stiffness improves conditioning of the normalized unknowns.
        radial = .1*(r-1)
        return self.n**2*f+.05*np.sum((r-1)**2),(tangent/r+radial*spin).ravel()

    def optimize(self, spin, a, h, iterations=1600):
        start = spin.ravel()
        out = minimize(self.objective,start,args=(a,h),method="L-BFGS-B",jac=True,
                       options=dict(maxiter=iterations,ftol=1e-15,gtol=2e-7,maxcor=12,maxls=50))
        quality = self.report(out.x,a,h)
        quality.update(iterations=int(out.nit),optimizer_success=bool(out.success),message=str(out.message))
        return normalize(out.x.reshape(self.n,self.n,3))[0],quality


def relative_tail_power(spin):
    k = np.fft.fftfreq(spin.shape[0])
    axes = (np.abs(k)[:,None]>.35) | (np.abs(k)[None,:]>.35)
    all_power = np.abs(np.fft.fft2(spin,axes=(0,1)))**2
    return float(all_power[axes].sum()/all_power.sum())


def normalize(v):
    r = np.linalg.norm(v,axis=-1,keepdims=True)
    if np.any(r<1e-14):
        raise ValueError("Missing spin direction")
    return v/r,r


def q_periodic(n):
    """Oriented solid-angle charge of an x-y periodic rectangular mesh."""
    right, up = np.roll(n,-1,axis=1),np.roll(n,-1,axis=0)
    corner = np.roll(right,-1,axis=0)
    def half_angle(a,b,c):
        dot = lambda v,w: np.sum(v*w,axis=-1)
        return np.arctan2(dot(a,np.cross(b,c)),1+dot(a,b)+dot(b,c)+dot(c,a))
    return float((half_angle(n,right,corner)+half_angle(n,corner,up)).sum()/TAU)


def upsample(spin, n):
    from scipy.signal import resample
    return normalize(resample(resample(spin,n,axis=0),n,axis=1))[0]


def run_point(a,h,ns,iters,model):
    result = {"a":a,"h":h,"uniform_energy":uniform(a,h)["energy"],
              "cycloid_x_energy":cycloid(a,h,np.linalg.norm(tensor(model)[:,0])).energy}
    for name in ("SkX","SC"):
        runs = []
        previous = {}
        for n in ns:
            C = Cell(n,name,model)
            records = []
            next_levels = {}
            for bias in (-.55,-1.35):
                initial = upsample(previous[bias],n) if bias in previous else C.seed(bias)
                q0 = q_periodic(initial)
                spin,p = C.optimize(initial,a,h,iters)
                p.update(grid=n,seed_bias=bias,initial_charge=q0)
                next_levels[bias] = spin
                records.append(p)
                print(a,h,name,n,bias,p,flush=True)
            previous = next_levels
            runs.append(records)
        result[name] = runs
    return summarize_point(result)


def summarize_point(result):
    """Gate observed seeded branches before comparing their energies."""
    summary = {}
    for branch in ("SkX","SC"):
        levels = result[branch]
        finalists = levels[-1]
        energies = [x["energy"] for x in finalists]
        gap = (abs(min(energies) - min(x["energy"] for x in levels[-2]))
               if len(levels)>1 else None)
        passed = (gap is not None and gap < 1e-6 and max(energies)-min(energies)<1e-6 and
                  all(x["optimizer_success"] and x["max_tangent"] < 3e-6 and
                      x["max_adjacent_angle_rad"] < .8 and x["tail_spectral_power_fraction"] < 1e-5 and
                      all(.32+1e-8 < t["inverse_scale"] < 3.-1e-8 and abs(t["virial"]) < 1e-10
                          for t in x["terms"]) for x in finalists))
        summary[branch] = {"energy":min(energies),
                           "last_grid_energy_difference":gap,
                           "passed_seeded_candidate_checks":passed}
    result["candidate_summary"] = summary
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("--point",action="append",nargs=2,type=float,required=True)
    p.add_argument("--grid",nargs="+",type=int,default=[25,37,49])
    p.add_argument("--iters",type=int,default=1600)
    p.add_argument("--model",choices=["rashba", "dresselhaus", "mixed_5_to_1"],default="rashba")
    args = p.parse_args()
    result = {"schema_version":1,"status":"finite_grid_seeded_candidate_comparison",
              "model":args.model,"paper_doi":"10.1103/PhysRevB.93.064428",
              "points":[]}
    for a,h in args.point:
        result["points"].append(run_point(a,h,args.grid,args.iters,args.model))
        args.out.write_text(json.dumps(result,separators=(",",":"),allow_nan=False)+"\n")

if __name__=="__main__":
    main()
