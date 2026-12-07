# Equilibrium phase reproduction: first boundary cut

This independent calculation follows the normalization and four candidate families of [Güngördü, Nepal et al., Phys. Rev. B 93, 064428 (2016)](https://doi.org/10.1103/PhysRevB.93.064428). It is a bounded comparison in the periodic **continuum** model, not a full reproduction of Figs. 3, 6 and 9, and not related to the units of the isolated atomistic strip. See [the solver and acceptance checks](PHASE_RELAXATION.md).

## Fig. 3: pure Rashba, $A_s J/D^2 = 0$

Both 2-D candidates used two independent initial biases, Fourier prolongation across 25 × 25, 37 × 37 and 49 × 49 grids, and self-consistent rectangular cell sizes. The compared spiral is the exact optimized-pitch coplanar winding branch. The square and uniform candidates lie above the lower SkX/spiral envelope at every point in this cut. Each SkX and square candidate passes the seeded convergence gate at all five points. The 37→49 grid change is below (4	imes10^{-13}) at the two bracket endpoints. Results are in $D^2/J$:

| $h=HJ/D^2$ | Spiral | SkX | Square | Uniform | SkX minus spiral |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.220 | −0.512291516 | −0.510509646 | −0.498828894 | −0.220 | +0.001781870 |
| 0.230 | −0.513454799 | −0.513417137 | −0.501971401 | −0.230 | +0.000037662 |
| 0.231 | −0.513574178 | −0.513711562 | −0.502289347 | −0.231 | −0.000137384 |
| 0.250 | −0.515948856 | −0.519432393 | −0.508457461 | −0.250 | −0.003483537 |
| 0.280 | −0.520117937 | −0.528954267 | −0.518685617 | −0.280 | −0.008836330 |

The calculated energy ordering changes within **0.230–0.231**, for these two tracked candidate branches. This does not exclude another lower-energy state. Fresh 49 × 49 solutions seeded directly with a third bias and reproducible weak noise agree with the bracket energies to (4	imes10^{-14}). The native SkX run at 0.230 has a maximum tangent residual (5.1	imes10^{-6}), above the (3	imes10^{-6}) acceptance gate; it corroborates the energy rather than replacing the two accepted runs. The three leading SkX Fourier pairs have equal power to about 10⁻⁶ and reciprocal directions consistent with triangular order. The square candidate has two equal leading orthogonal pairs.

**Published curve versus numerical cut.** The [published Fig. 3 at PDF page 5](https://arxiv.org/pdf/1510.04262#page=5) shows a nearby, but not identical, crossing. Reading the arXiv v3 PDF page raster at 1200 px height gives `a = 0` at x ≈ 284, `h = 0` at y ≈ 383, `h = 2` at y ≈ 136, and the crossing stroke centered near y ≈ 353 when read in the neighboring columns. This is a visual estimate of **h ≈ 0.24**, with reading precision of order 0.01 from the stroke width and raster calibration, not an uncertainty estimate from the authors. The new bracket is not the published curve digitized more precisely and should not be presented as an exact match. The root precision is within this numerical candidate setup; larger cells, different candidate relaxations, and original numerical data/settings still matter for a quantitative comparison.

## Fig. 6: 5:1 mixed $D_R/D_D$, published Fig. 7/8 coordinates

At `(a, h) = (0.4, 1.2)`, the deformed three-wave branch has $f=-0.803940155$, below the square seed (-0.803746789); spiral/uniform floor is (-0.800000000). Both 2-D branches pass initial grid/seed convergence checks. This is in the same ordering as the Fig. 7 SkX example among these candidates.

At `(a, h) = (0.6, 1.3)`, the tested three-wave branch has $f=-0.732538961$, **below** the square-seeded (-0.731467637), although Fig. 8 labels the shown arrangement as square. The exact coplanar spiral has (f=-0.700242253) and uniform has (f=-0.700000000). Both tested branches pass the 25/37/49 grid/seed checks and energy replay from the fresh 49-grid start. The relaxed three-wave branch has Q = +2 in its rectangular cell and three dominant Fourier pairs; the two oblique pairs each have 66% of the strongest pair's power. The square-seeded branch has two leading axial pairs. Thus this numerical implementation **does not reproduce the published ordering at this point**. [A six-angle rotation sensitivity test](PHASE_ORIENTATION.md) did not close the gap for rectangular cells. Before drawing a general disagreement, check additional square starts, shear and supercells, numerical methods, and original run data. Fig. 9 remains at the earlier [analytic/variational benchmark](PHASE_REFERENCE.md); no boundaries were calculated there.

## Reproduce

From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python research/skyrmion-dynamics/phase_reproduction.py \
  /tmp/phase-reproduction.json
```

[Result data](results/phase-reproduction.json) retains every grid/seed energy and convergence measure, plus fresh native-grid configurations' Fourier diagnostics. The JSON distinguishes candidate bracket, comparison points, and raw independent diagnostics. Candidate energies are not evidence for true switching fields or physical survival.
