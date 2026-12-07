# E5 · Two ways to erase a skyrmion

A skyrmion in the interior can unwind locally; the same skyrmion can also leave through a physical edge. In this matched 4 T calculation, reaching the edge-escape saddle cost **31.0 meV** above the starting state, compared with **37.7 meV** for interior collapse. That's a difference of **6.7 meV**, or **18%** of the collapse barrier. The comparison concerns two resolved pathways in one model. It is not a lifetime prediction, a laboratory measurement, or a proof that escape is always preferred.

## What was held fixed

The [validated nearest-neighbor Hamiltonian](PHYSICAL_MODEL.md) gives the same exchange, interfacial DMI, anisotropy, magnetic moment, and perpendicular bias to both paths. The main run uses 48 × 72 sites on a triangular monolayer (0.272 nm spacing), periodic along the first primitive vector and open at the two constant-row edges. With that spacing, the separation of the outermost rows is about 16.7 nm. The solver relaxes the nominally field-polarized background first: missing DMI bonds cant the edge spins, so the correct end state is **not** a perfectly uniform open configuration. Both bands start from the same centered metastable skyrmion and end at that same edge-canted background.

The calculation uses Spirit 2.2.0, revision `e82250d3b1441`, double-scalar build. An independent NumPy calculation agreed with random-state Spirit energies to within 1.7 × 10⁻⁸ meV/spin for the mixed boundary, and with directional finite differences within 1.6 × 10⁻⁴ meV (energy API precision from E2). See [the engine check](results/barrier-engine-check.json).

## What happened along the two paths

- **Interior collapse:** the core shrank into the interior lattice. On the optimized band, one elementary triangle crossed the Berg–Lüscher solid-angle branch cut shortly after the saddle. Q changed by one unit, from approximately −1 to 0. This is a local loss of the interpolation underlying the continuum winding argument, in the atomistic energy landscape. It is not an artifact of downsampling a prescribed smooth texture.
- **Edge escape:** the core approached the edge and the charge inside the strip changed continuously along the sampled path. The open domain does not force Q to be integral. No solid-angle branch crossing was detected on the interpolated band. The ending background had charge approximately zero.
- **Distance along the band is not time.** For the plots, adjacent images are joined by the shortest rotation at each site; the horizontal coordinate is cumulative product-sphere distance, normalized to [0, 1]. A 65-point scan in each interval that could approach the branch cut brackets sign changes in the triangle's triple product. The interior branch root was refined with Brent's method and had denominator approximately −0.5. This audit detects crossings along the sampled/interpolated bands; it does not prove that every possible escape trajectory stays smooth.

## How the barriers were checked

Geodesic nudged elastic bands (GNEB) were initialized with either an interior-collapse interpolation or a translating seed aimed through the open edge. Both endpoints were fixed during the band optimization. A climbing image then refined the highest sampled configuration. After convergence, the saddle estimates had independent maximum tangent-gradient residuals below 6 × 10⁻⁷ meV per spin for the 48 × 72 comparison. The lowest three Hessian eigenvalues were approximately (−7.3842, 0.3156, 0.3156) meV for interior collapse and (−0.6726, 2.5 × 10⁻⁷, 0.2383) meV for escape. The tiny second mode at the escape saddle is numerically near-flat. Only one clearly negative mode was found in each case; its curvature also agreed with a finite-difference test. Perturbing along that mode in opposite directions and relaxing returned to the skyrmion and edge-canted basins respectively. A local minimum and its translated copy can be energetically indistinguishable at this precision.

| Sites (along × across) | Images | Interior barrier (meV) | Escape barrier (meV) |
| --- | ---: | ---: | ---: |
| 32 × 24 | 17 | 24.918 | 16.678 |
| 32 × 24 | 33 | 24.918 | 16.678 |
| 48 × 36 | 33 | 35.490 | 28.474 |
| 48 × 48 | 25 | 37.389 | 30.655 |
| 48 × 56 | 25 | 37.610 | 30.910 |
| 48 × 56 | 41 | 37.610 | 30.910 |
| 48 × 72 | 33 | 37.682 | 30.991 |
| 64 × 56, both directions periodic | 25 | 37.686 | No open edge |

The 25- and 41-image bands gave the same rounded barriers at 48 × 56. The two strip barriers moved by less than 0.09 meV from 48 × 56 to 48 × 72, and the wider strip's interior result approached the periodic control. The narrow strips give substantially smaller barriers. Convergence of a particular saddle does not rule out asymmetric paths, defects, or other mechanisms.

## Test it and extend it

Install the pinned [field-gate dependencies](requirements-field-gate.txt), with `matplotlib` only if rendering the figure. Run from the repository root:

```sh
export PYTHONPATH=.
export OPENBLAS_NUM_THREADS=1
for route in strip_bulk edge; do
  python research/skyrmion-dynamics/barrier_gate.py "/tmp/barrier-$route" \
    --nx 48 --ny 72 --images 33 --iterations 6000 --field 4 --route "$route"
  python research/skyrmion-dynamics/validate_barrier.py "/tmp/barrier-$route.json"
done
python research/skyrmion-dynamics/export_barrier_summary.py \
  /tmp/barrier-strip_bulk.audit.json /tmp/barrier-edge.audit.json \
  frontend/src/data/barrierGate.json
python research/skyrmion-dynamics/plot_barrier.py \
  /tmp/barrier-strip_bulk /tmp/barrier-edge /tmp/skyrmion-barriers.png
```

The exact [interior audit](results/barrier-4T-interior.json) and [edge audit](results/barrier-4T-edge.json) contain per-image energies and charges, the saddle checks, and downhill outcomes. To reproduce the engine check, use `PYTHONPATH=.:research/skyrmion-dynamics python -c 'from field_gate import compare; print(compare([(9,7,(True,False))]))'`.

A practical follow-up is to keep the calibrated material and field fixed, then vary distance to an edge, temperature, and pulse conditions separately. Track final state, location of charge loss, and survival curves over repeated runs. Barriers set an activation energy scale, but rates also depend on prefactors and available pathways. [Bessarab et al.](https://doi.org/10.1038/s41598-018-21623-3) found a field-dependent crossover in a different calibrated Pd/Fe/Ir model. [Muckel et al.](https://doi.org/10.1038/s41567-020-01101-2) used spin-polarized STM to distinguish distinct collapse mechanisms; that is an experimental point of comparison, not a validation of the numbers here. A 7 T pilot did not resolve the escape band at the stated force tolerance; we do not infer a crossover from that pilot. The next necessary check is a matched field and temperature sweep with continued saddles before assigning a dominant route or making quantitative lifetime claims.
