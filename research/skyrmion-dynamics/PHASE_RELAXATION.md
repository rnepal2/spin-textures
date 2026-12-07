# Continuum equilibrium: selected pure-Rashba comparisons

This spot-checks the zero-temperature continuum model in [Güngördü, Nepal et al., Phys. Rev. B 93, 064428 (2016)](https://doi.org/10.1103/PhysRevB.93.064428), with the signs and scales checked in [the analytic reference](PHASE_REFERENCE.md). It compares four **candidate families** at three published parameter points. It does not independently establish the full phase diagram, the global minimum over all configurations, a finite-temperature phase transition, or an atomistic skyrmion collapse field.

## Result

All axes and densities are dimensionless: (a=A_sJ/D^2, h=HJ/D^2), and (f) in (D^2/J). Lower is better. Values shown for the 2-D seeds are the lowest computed at 49 × 49.

| Reference | (a, h) | Uniform | Optimized coplanar spiral or uniform floor | SkX seed | Square seed |
| --- | --- | ---: | ---: | ---: | ---: |
| Fig. 4, localized SkX | (0.0, 0.7) | −0.7000000 | −0.7000000 | **−0.7281509** | −0.7266997 |
| Fig. 4, easy-plane SkX | (0.8, 0.7) | −0.1531250 | −0.2263521 | **−0.2948114** | −0.2881528 |
| Fig. 5, published square cell | (1.5, 1.4) | −0.3266667 | −0.3266667 | unresolved | −0.3314701 |

At both SkX examples, the SkX-seeded branch beats the checked competitors. Its lead over the square-seeded branch is (0.0014512) and (0.0066586), respectively. Each SkX example relaxes to a cell with aspect ratio approximately (sqrt 3) and charge (+2) (two triangular cells); each square seed retains charge (+1) per square unit cell. The two candidate branches' numerical densities changed by less than (10^{-10}) from the 37 to 49 grid at these two points, with both starts consistent. The Fig. 5 square branch beats the uniform and restricted spiral references, but the SkX-seeded competitor fails the cross-grid and stationarity checks. Its raw numerical energy is retained in the data for diagnosis only. This run does **not** determine the ordering at the square-cell point.

## Method and checks

- Represent a periodic texture by unit spins on a rectangular collocation grid. Exchange and DMI use Fourier derivatives of the periodic magnetization. Apply the paper's (+h n_z+a n_z^2) convention and pure Rashba DMI.
- Start from the two- and three-wave forms of Eq. (8) with two specified uniform (n_z) bias values before normalization. Use a strictly periodic (4pi 	imes 4pi/sqrt3) reference rectangle for the three-wave ansatz (two primitive triangular units), and (2pi 	imes 2pi) for the square ansatz. These are reference coordinates, not fixed physical pitches.
- Minimize with L-BFGS in normalized spin coordinates, optimizing each inverse length independently at each objective evaluation using the exchange-DMI quadratic from Appendix E. For a fixed profile it gives (s_mu=-D_mu/(2J_mu)), clipped to ([0.32,3]) to bound the checked cell family. When the optimum is interior, (2F_J^mu+F_D^mu=0) in each active direction. Check that the last-resolution cells are not on the bounds.
- Run 25, 37, and 49 points per direction and carry each seed independently to the next grid by periodic Fourier interpolation. Require agreement of the last two grid energies and the two distinct seeds to (10^{-6}), a maximum tangential residual below (3	imes10^{-6}) for both last-grid seeds, maximum neighbor angle below 0.8 rad, and Fourier tail power fraction below (10^{-5}). These are practical numerical acceptance checks, not mathematical error bounds or proof of ground-state uniqueness.
- The 1-D comparator uses the exact winding solution with optimized pitch from the reference. Where that restricted family does not beat uniform, the table shows the uniform energy rather than inventing a finite-pitch spiral candidate. General 1-D cones and other orientations, alternate cells, and competing initial configurations are not exhausted by this benchmark.

From the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python research/skyrmion-dynamics/phase_relaxation.py \
  /tmp/phase-relaxation-rashba.json --point 0 .7 --point .8 .7 --point 1.5 1.4
OPENBLAS_NUM_THREADS=1 python -m unittest discover research/skyrmion-dynamics \
  -p 'phase_*test.py'
```

[Data](results/phase-relaxation-rashba.json) retains every seed/grid record, including failed finite-grid candidates, both physical cell lengths, the independent scale terms, charge and residuals. Tests check the directional gradient through optimized scales and normalization, a free-pitch analytic helix against the Fourier solver, and periodic charge under seed refinement. To reproduce the rest of Figs. 3, 6 and 9, address the unresolved Fig. 5 branch with finer grids and continuation from nearby cells, add mixed and tilted DMI symmetries and more 1-D candidates, then resolve energy crossings with bidirectional seed sweeps. Use additional cell shapes and starts to test whether the resulting boundaries depend on initialization.
