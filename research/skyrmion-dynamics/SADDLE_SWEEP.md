# Field-dependent energy barriers

At 4 T, edge escape is the cheaper of the two measured paths. At 5 T the ordering has flipped. The two sampled points **4.550 T and 4.575 T** bracket the energy-order reversal, in both 48 × 72 and 48 × 56 strips. This bracket describes the two continued saddles of this nearest-neighbor model, not a thermal-rate crossover or a laboratory switching field.

| Field (T) | 48 × 72 interior (meV) | 48 × 72 edge (meV) | 48 × 56 interior (meV) | 48 × 56 edge (meV) |
| ---: | ---: | ---: | ---: | ---: |
| 4.000 | 37.6816 | 30.9913 | 37.6105 | 30.9097 |
| 4.500 | 28.7256 | 28.1127 | 28.6824 | 28.0613 |
| 4.550 | 27.9365 | 27.8493 | 27.8954 | 27.8001 |
| 4.575 | 27.5485 | 27.7190 | 27.5083 | 27.6709 |
| 5.000 | 21.5635 | 25.6470 | 21.5366 | 25.6135 |
| 6.500 | 7.4134 | 19.8770 |  |  |

## Method and failure boundary

Start with the stationary 4 T images from the [validated geodesic bands](BARRIER_GATE.md). Change only the perpendicular bias. At each new field, independently relax the common skyrmion start and edge-canted end, then solve for zero tangent force at each saddle using the sparse constrained Hessian. A damped Newton trust step uses residual reduction, not energy minimization. If the nearly flat along-edge translation causes an edge solve to stall, retry from a lattice-reflection-symmetric seed, projecting each step into that symmetry. Reflection is a symmetry of the mixed-boundary reference Hamiltonian (tested on random spins). Full-space tangent residual and Hessian checks are still required, not only symmetry-restricted ones. We allow an eigenvalue within 10⁻⁵ meV of zero as numerically soft.

At each accepted point the barrier is measured from the relaxed skyrmion at that field. Independently evaluate gradients and the lowest three eigenvalues; perturb along the unstable mode in opposite directions and relax. Match the skyrmion and edge-canted basins by energy, charge and tangent residual. This establishes stationary connections for the tracked configurations, not completeness of the path network at each field. The first broad run was valid through **6.50 T**. At 6.75 T, two descents from the candidate edge saddle ended in the background, rather than opposite basins; it was excluded. That test does **not** prove an edge route ceases to exist beyond that field. No 7 T barrier or lifetime is inferred from the failed continuation.

The softer transverse edge mode is along the periodic axis. The thermal route ratio needs the route-specific prefactors and available edge multiplicity. At 4 T and 30 K the barrier-only factor favoring the edge is about 13.3; an edge prefactor below 7.5% of the interior prefactor would reverse that ordering at this temperature. See [Bessarab et al.](https://doi.org/10.1038/s41598-018-21623-3) for the role of translational modes and track width, and [Schrautzer et al.](https://doi.org/10.1038/s41524-026-02034-9) for parameter-sensitive prefactors.

## Reproduce

Generate the two matching 4 T bands with [the E5 commands](BARRIER_GATE.md) for 48 × 72 (33 images) and 48 × 56 (25 images), retaining the .npz and raw .json files. For each size:

```sh
export PYTHONPATH=.
export OPENBLAS_NUM_THREADS=1
python research/skyrmion-dynamics/saddle_sweep.py \
  /tmp/barrier-strip_bulk /tmp/barrier-edge /tmp/sweep-fine \
  --fields 4 4.5 4.525 4.55 4.575 4.6 4.7 5
python research/skyrmion-dynamics/saddle_sweep.py \
  /tmp/barrier-strip_bulk /tmp/barrier-edge /tmp/sweep-wide
python research/skyrmion-dynamics/export_saddle_sweep.py \
  frontend/src/data/saddleSweep.json /tmp/sweep-fine.json /tmp/sweep-wide.json
python research/skyrmion-dynamics/plot_saddle_sweep.py \
  frontend/src/data/saddleSweep.json /tmp/field-barrier-crossover.png
PYTHONPATH=.:research/skyrmion-dynamics python research/skyrmion-dynamics/saddle_sweep_test.py
```

The comparison figures use only accepted points, keep field and energy axes explicit, and do not extrapolate through unresolved tests.
