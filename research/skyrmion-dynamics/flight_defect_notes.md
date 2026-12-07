# Local anisotropy changes a barrier without changing winding

**Presentation result.** At perpendicular bias 4 T in the same nearest-neighbor atomistic model, softening one Gaussian anisotropy patch (`σ = 0.85 nm`, peak reduction 0.375 meV/site) raised the **centered interior annihilation barrier** from 37.686 to 46.957 meV, about 25%. The relaxed skyrmion retained $Q=-1$. This is a change in energetic stability, not a change in its topological class.

| Peak change in $K$ (meV/site) | Relaxed skyrmion energy (meV) | Centered saddle energy (meV) | Barrier (meV) | Retained-to-uniform bias bracket (T) |
|---:|---:|---:|---:|---:|
| 0 | 49.147 | 86.833 | 37.686 | 8.40625–8.43750 |
| −0.125 | 43.896 | 84.682 | 40.786 | 8.78125–8.81250 |
| −0.250 | 38.605 | 82.483 | 43.878 | 9.15625–9.18750 |
| −0.375 | 33.273 | 80.230 | 46.957 | 9.53125–9.56250 |

The two energy columns use a uniform saturated reference, and their difference is the barrier. The patch lowers the saddle energy, but lowers the relaxed skyrmion by more. With the stronger patch those decreases are 6.603 and 15.873 meV respectively. The field columns come from a separate continuation experiment: spin relaxations with increasing bias and no pulse, heating, or torque. The table uses 48² sites for both tests.

## What was verified

- Same field, same Hamiltonian, same boundary conditions, same centered route. The only change in the barrier comparison is the amplitude of the spatially varying easy-axis anisotropy. The local Gaussian patch is synthetic, not a calibrated material defect.
- Starting at the earlier clean-strip GNEB center-collapse image, recenter the actual three-spin core in a fully periodic lattice, blend the old open edge background toward $+z$, then solve the full tangent stationary equations. Continue the stationary point to the three amplitudes without imposing a fixed core or reflection constraints.
- On both **48² and 64²** lattices, all eight stationary states had exactly one negative tangent eigenvalue, a positive next eigenvalue, and maximum tangent residual below $3\times10^{-7}$ meV. A normalized finite-difference perturbation corroborated the negative curvature within $1.4\times10^{-5}$ meV. Relaxing from opposite signs of that eigenvector reached the matched skyrmion basin and uniform basin. The sharpest 48²/64² barrier difference was below **0.000033 meV**. The clean skyrmion is nearly translation-degenerate; increasing the soft-patch depth lifts the near-zero translational modes.
- Reused clean and −0.250 meV continuation outcomes from [the original defect test](defect_gate.md), with two newly matched amplitudes; both new brackets reproduced exactly in 64² at a smaller initial step. Field brackets are convergence evidence for a numerical relaxation protocol, not universal spinodals or physical pulse erasure fields.
- This identifies one stationary annihilation route in a model without an open edge. No claim is made that it is the lowest barrier among all possible asymmetric, off-center, or depinning-first routes. The barrier is not a lifetime. The width dependence of the clean strip in [the barrier study](BARRIER_GATE.md) is a separate confinement control.

## Reproduce

From the project root, with the pinned research Python dependencies and recorded clean GNEB run from the barrier study:

```sh
export PYTHONPATH=. OPENBLAS_NUM_THREADS=1
D=research/skyrmion-dynamics
# Seed is the basename of the 48×72, 33-image, 4 T strip_bulk JSON + NPZ pair.
python "$D/flight_defect_saddle.py" /path/to/48-72-33-strip_bulk-B4 /tmp/saddle.json
python "$D/defect_gate.py" /tmp/weak-patches.json --size 48 --amplitudes -.125 -.375 --scan --shift-sites 0 4 9
python "$D/defect_gate.py" /tmp/weak-patches-64.json --size 64 --amplitudes -.125 -.375 --scan --shift-sites 0 4 --field-step .25
python "$D/flight_defect_checks.py"
python "$D/flight_defect_plot.py" /tmp/saddle.json /tmp/weak-patches.json "$D/results/defect-48.json" /tmp/defect-panel.svg --theme dark
```

[Saved saddle evidence](results/flight_defect_saddle.json) includes the original seed checksum, endpoint energies, local Hessian eigenvalues and downhill states. The [48² continuation record](results/flight_defect_weak_families.json) and [64² continuation record](results/flight_defect_weak_families_64.json) preserve the two new amplitudes and all intermediate steps.
