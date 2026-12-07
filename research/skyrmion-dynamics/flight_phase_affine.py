"""Periodic continuum relaxation with all four affine derivative coefficients free."""
import argparse
import json
from pathlib import Path
import numpy as np

from phase_relaxation import Cell, normalize, q_periodic, relative_tail_power, upsample
from phase_reference import TAU, tensor, uniform, cycloid


class AffineCell(Cell):
    def __init__(self, n, kind, model, repeats=1, orientation=0.):
        super().__init__(n, kind, model)
        self.x_range *= repeats
        self.repeats = repeats
        self.lab_dmi = tensor(model)
        self.ks = (
            (TAU * np.fft.fftfreq(n, self.x_range / n))[None, :, None],
            (TAU * np.fft.fftfreq(n, self.y_range / n))[:, None, None],
        )
        self.seed_coordinates = np.meshgrid(
            np.linspace(0, self.x_range, n, endpoint=False),
            np.linspace(0, self.y_range, n, endpoint=False),
        )
        r = np.deg2rad(orientation)
        axes = np.array([[np.cos(r), -np.sin(r)], [np.sin(r), np.cos(r)]])
        self.dmi = self.lab_dmi @ axes  # seed polarization only

    def derivatives(self, spin):
        w = np.fft.fft2(spin, axes=(0, 1))
        return w, [np.fft.ifft2(1j*k*w, axes=(0, 1)).real for k in self.ks]

    def evaluate(self, spin, a, h, gradient=True):
        w, dn = self.derivatives(spin)
        flat = np.array(dn).reshape(2, -1)
        gram = flat @ flat.T / self.n**2
        chirality = np.array([
            np.cross(spin, d).mean(axis=(0,1)) for d in dn
        ]) @ self.lab_dmi
        # A[lab axis, reference axis]; <|A grad n|²>/2 + tr(A chirality).
        # Truncated pseudoinverse only when reference coordinates are nearly flat.
        A = -chirality.T @ np.linalg.pinv(gram, rcond=1e-11)
        Ga = A.T @ A
        J = .5*np.einsum('ij,ij', Ga, gram)
        D = np.einsum('ij,ji', A, chirality)
        val = float(J + D + np.mean(a*spin[...,2]**2+h*spin[...,2]))
        if gradient:
            q = sum(Ga[i,j]*self.ks[i]*self.ks[j] for i in range(2) for j in range(2))
            g = np.fft.ifft2(q*w, axes=(0, 1)).real
            g[...,2] += 2*a*spin[...,2]+h
            for j in range(2):
                g += 2*np.cross(dn[j], self.lab_dmi @ A[:, j])
        else:
            g = None
        return val,g,(A,J,D,gram,chirality)

    def report(self, z, a, h):
        s = normalize(z.reshape(self.n, self.n,3))[0]
        f,g,(A,J,D,gram,M) = self.evaluate(s,a,h)
        tangent = g-(g*s).sum(axis=-1,keepdims=True)*s
        angles = [np.arccos(np.clip((s*np.roll(s,1,axis=i)).sum(axis=-1),-1,1)).max()
                  for i in range(2)]
        G = np.linalg.pinv(A.T) @ np.diag([self.x_range,self.y_range])
        cos = (G[:,0] @ G[:,1])/(np.linalg.norm(G[:,0])*np.linalg.norm(G[:,1]))
        # A negative determinant is a legitimate reflected physical cell;
        # topological charge flips when reference coordinates reverse orientation.
        det = np.linalg.det(A)
        ref_charge = q_periodic(s)
        w = np.fft.fft2(s,axes=(0,1))
        P = (abs(w)**2).sum(axis=-1)
        ix = np.rint(np.fft.fftfreq(self.n)*self.n).astype(int)
        modes = sorted([(float(P[i,j]), int(kx), int(ky))
                        for i,ky in enumerate(ix) for j,kx in enumerate(ix)
                        if kx>0 or (kx==0 and ky>0)],reverse=True)
        peaks = [{"power_rel":p/modes[0][0],
                  "k_lab":(A @ [TAU*kx/self.x_range, TAU*ky/self.y_range]).tolist(),
                  "index":[kx,ky]} for p,kx,ky in modes[:4]] if modes[0][0]>1e-22 else []
        return dict(energy=f, max_tangent=float(np.linalg.norm(tangent,axis=-1).max()),
                    max_adjacent_angle_rad=float(max(angles)), tail=relative_tail_power(s),
                    affine_derivative_map=A.tolist(), real_cell_columns=G.tolist(),
                    determinant=float(det),
                    singular_values=np.linalg.svd(A,compute_uv=False).tolist(),
                    real_cell_angle_deg=float(np.degrees(np.arccos(np.clip(cos,-1,1)))),
                    affine_residual=float(np.linalg.norm(A @ gram+M.T)),
                    exchange=J,dmi=D,reference_charge=ref_charge,
                    physical_charge=float(ref_charge*np.sign(det)), peaks=peaks,
                    mean_nz=float(s[...,2].mean()))


def run(kind, model, repeats, orientation, bias, ns, a, h, noise):
    s = None
    rows = []
    for n in ns:
        c = AffineCell(n,kind,model,repeats,orientation)
        if s is None:
            s = c.seed(bias)
            if noise:
                s = normalize(s+noise*np.random.default_rng(28191).normal(size=s.shape))[0]
        else:
            s=upsample(s,n)
        s,row=c.optimize(s,a,h,iterations=2300)
        row["n"]=n
        rows.append(row)
        print(n,kind,repeats,orientation,row["energy"],row["max_tangent"],
              row["real_cell_angle_deg"],row["physical_charge"],flush=True)
    lo,hi=rows[-2:]
    accepted=(
        abs(hi["energy"]-lo["energy"]) < 1e-6 and hi["optimizer_success"]
        and hi["max_tangent"] < 3e-6 and hi["max_adjacent_angle_rad"] < .9
        and hi["tail"] < 1e-5 and min(hi["singular_values"]) > .15
        and max(hi["singular_values"]) < 4 and hi["affine_residual"] < 1e-9
        and abs(hi["physical_charge"]-repeats*(1 if kind=="SC" else 2))<1e-5)
    return dict(kind=kind,model=model,repeats_x=repeats,orientation=orientation,
                seed_bias=bias,noise=noise,a=a,h=h,rows=rows,accepted=bool(accepted),
                uniform=uniform(a,h)["energy"],
                coplanar_spiral_witness=cycloid(a,h,np.linalg.norm(tensor(model)[:,0 if model!="tilted_atan_0p1" else 1])).energy)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("--kind",choices=["SC","SkX"],required=True)
    p.add_argument("--model",default="mixed_5_to_1")
    p.add_argument("--repeats",type=int,default=1)
    p.add_argument("--orientation",type=float,default=0.)
    p.add_argument("--bias",type=float,default=-.55)
    p.add_argument("--ns",type=int,nargs="+",default=[25,37,49])
    p.add_argument("--a",type=float,default=.6)
    p.add_argument("--h",type=float,default=1.3)
    p.add_argument("--noise",type=float,default=.002)
    v=vars(p.parse_args())
    out=v.pop("out")
    out.write_text(json.dumps(run(**v),separators=(",",":"),allow_nan=False)+"\n")
