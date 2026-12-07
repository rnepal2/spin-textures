"""Selected continuum Fig. 3 boundary cut and Fig. 6 spot checks, not full maps."""
import argparse
import json
from pathlib import Path

import numpy as np

from phase_relaxation import Cell, run_point


def fourier_character(spin, lengths):
    """Report one mode per inversion pair and a possible half-translation."""
    n = spin.shape[0]
    # Integer reference cell frequencies: compare physical peaks only after scales.
    k = np.rint(np.fft.fftfreq(n)*n).astype(int)
    power = np.sum(np.abs(np.fft.fft2(spin,axes=(0,1)))**2,axis=-1)
    modes = []
    for iy, ky in enumerate(k):
        for ix,kx in enumerate(k):
            if kx > 0 or kx == 0 and ky > 0:
                modes.append((float(power[iy,ix]),int(kx),int(ky)))
    modes.sort(reverse=True)
    pairs = []
    for p,kx,ky in modes[:4]:
        wave = [float(2*np.pi*kx/lengths[0]),float(2*np.pi*ky/lengths[1])]
        pairs.append({"index":[kx,ky],"physical_wave":wave,"relative_power":p/modes[0][0]})
    odd_x, odd_y = (k[None,:]%2==1),(k[:,None]%2==1)
    odd_both = np.logical_xor(odd_x,odd_y)
    power[0,0] = 0.
    fractions = {}
    for key,mask in (("x",odd_x),("y",odd_y),("x_and_y",odd_both)):
        fractions[key] = float(np.sum(power*mask)/np.sum(power))
    return {"strongest_mode_pairs":pairs,"relative_power_in_modes_negated_by_half_shift":fractions}


def independent_starts():
    checks = {"pure_boundary": [], "mixed_structure": []}
    for model,a,h,n,out in (
        ("rashba",0.,.230,49,"pure_boundary"),("rashba",0.,.231,49,"pure_boundary"),
        ("mixed_5_to_1",.4,1.2,49,"mixed_structure"),("mixed_5_to_1",.6,1.3,49,"mixed_structure")
    ):
        for k in ("SkX","SC"):
            C = Cell(n,k,model)
            initial = C.seed(-.90)
            # New bias, native 49 grid, small reproducible symmetry breaking.
            rng = np.random.default_rng(779)
            initial += .001*rng.normal(size=initial.shape)
            initial /= np.linalg.norm(initial,axis=-1,keepdims=True)
            spin,q = C.optimize(initial,a,h,iterations=2400)
            q.update(model=model,a=a,h=h,grid=n,seed=k,seed_bias=-.9,noise_seed=779,
                     **fourier_character(spin,q["cell_lengths"]))
            checks[out].append(q)
            print("independent",model,(a,h),k,q["energy"],q["max_tangent"],q["strongest_mode_pairs"][:3],flush=True)
    return checks


def compact_point(point):
    result = {k:v for k,v in point.items() if k not in ("SC","SkX")}
    keys = ("grid","seed_bias","energy","max_tangent","charge","max_adjacent_angle_rad",
            "tail_spectral_power_fraction","optimizer_success","cell_lengths")
    for family in ("SkX","SC"):
        result[family] = [[{key:row[key] for key in keys} for row in level]
                          for level in point[family]]
    return result


def compile_record(pure, mixed, independent):
    signs = []
    for p in pure:
        sk = p["candidate_summary"]["SkX"]
        sc = p["candidate_summary"]["SC"]
        sp, fm = p["cycloid_x_energy"],p["uniform_energy"]
        if not (sk["passed_seeded_candidate_checks"] and sc["passed_seeded_candidate_checks"]):
            raise RuntimeError(f"Unresolved branch in candidate bracket at {p['h']}")
        if min(sk["energy"],sp) >= min(sc["energy"],fm):
            raise RuntimeError(f"Third competitor wins at {p['h']}; no direct bracket")
        signs.append({"h":p["h"],"skx_minus_spiral":sk["energy"]-sp})
    crossing = [([a["h"],b["h"]]) for a,b in zip(signs,signs[1:])
                if a["skx_minus_spiral"]*b["skx_minus_spiral"]<0]
    return {"schema_version":1,"status":"bounded_candidate_comparisons_not_full_phase_maps",
            "source":"10.1103/PhysRevB.93.064428",
            "pure_A_sJ_over_D_squared_zero":{"points":[compact_point(p) for p in pure],"gap":signs,
                                           "sign_changing_candidate_brackets":crossing},
            "mixed_5_to_1_published_examples":[compact_point(p) for p in mixed],
            "native_grid_additional_seed_diagnostics":independent}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("--load-points-from",type=Path,
                   help="Optional previously computed phase_relaxation cache directory")
    p.add_argument("--independent-only",action="store_true",
                   help="Write only independent seed diagnostics, without repeating the cut")
    args = p.parse_args()
    def point(group, token, model, a, h):
        if args.load_points_from:
            f = args.load_points_from/f"phase-repro-{group}-{token}.json"
            result = json.loads(f.read_text())
            r = result["points"][0]
            if result["model"] != model or (r["a"],r["h"]) != (a,h):
                raise ValueError(f"Wrong model/coordinates in cached result {f}")
            return r
        return run_point(a,h,[25,37,49],1600,model)
    if args.independent_only:
        record = independent_starts()
    else:
        pure = [point("pure",token,"rashba",0.,float(token))
                for token in (".22",".230",".231",".25",".28")]
        mixed = [point("mixed",token,"mixed_5_to_1",float(token),h)
                 for token,h in ((".4",1.2),(".6",1.3))]
        record = compile_record(pure,mixed,independent_starts())
    args.out.write_text(json.dumps(record,separators=(",",":"),allow_nan=False)+"\n")

if __name__=="__main__":
    main()
