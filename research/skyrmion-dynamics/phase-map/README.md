# Equilibrium candidate map: periodic pure Rashba at 0 K

Compares the lowest checked candidate energies in the nondimensional periodic continuum model of [Güngördü, Nepal et al., Phys. Rev. B **93**, 064428 (2016)](https://doi.org/10.1103/PhysRevB.93.064428), equations (2)–(3), [Fig. 3 (pure Rashba)](https://arxiv.org/pdf/1510.04262#page=5). The same paper's [Figs. 6 and 9](https://arxiv.org/pdf/1510.04262#page=6) are separate mixed and tilted DMI cases.

**These are candidate equilibrium energies, not metastable skyrmion survival.** The continuum axes are \(a=A_sJ/D^2\) and \(h=HJ/D^2\), coordinates are in \(J/D\), and average energy density is in \(D^2/J\). Onsite terms have signs \(+a n_z^2 + h n_z\); spin length is one. There is no conversion from these dimensionless axes to the separate atomistic pulse and thermal studies.

## Method and limits

- At each point the analytic uniform state competes with free-profile 1-D helicoid or tilted-wave starts, periodic square starts, and periodic three-wave starts. Lattice periods and affine cell shape are optimized; the 2-D calculation uses Fourier interpolation, pointwise normalization and oversampled quadrature. The Fourier pattern and topology classify the converged configuration, not its initialization. The two-dimensional triangular seed uses a rectangular cell containing two primitive cells.
- Standard 2-D parameters are 17 and 29 Fourier grid nodes per reference axis, with independent quadrature at roughly 3 times the parameter grid; finer runs reach 37 nodes. Qualification uses the independent tangent residual and quadrature change as well as the fit-grid energy difference and cell-rank check. The 1-D relaxation uses 65 and 129 nodes. A lower unqualified candidate, competing branches with too-close energies, or an unclassified winning state leaves the label unresolved. At some fields a candidate branch fails validation or relaxation goes to another family. No lower unseen state is excluded.
- Narrow vertical segments denote two-family crossings bracketed by signed energy differences at both tested endpoints. An isolated candidate ordering change without both states resolved at both ends does not get a segment. Regions are not filled by interpolation. The results folder preserves the completed continuation checkpoint at the time of this review. The stricter prior doubled-cell check at the square anchor is in [the equilibrium follow-up](../followups/equilibrium/RESULTS.md).
- Do not interpret the entire sampled anisotropy window as a full phase-diagram reproduction. In particular, multiple start orientations and larger/deformed supercells should be explored near unresolved cells; continuous boundaries need adequately close, independent brackets. The mixed and tilted solver spot checks are not replacements for the published phase diagrams.

## Reproduce

From this directory, with Python plus NumPy, SciPy and Matplotlib:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python test_scan.py
python scan.py --points initial.json
python scan.py --points broad.json
python scan.py --fine --points fine-first.json
python scan.py --points sample-refine.json
python scan.py --points boundary-1.json
python scan.py --fine --points fine-square-transition.json
python scan.py --points boundary-2.json
python profiles.py
# Archived continuation records are included; replay with python continuation.py.
python crosscheck.py
python analyze.py
python verify_refinements.py
python plot.py
python asymmetric.py
```

`summary.json` records the per-family checked energies and local brackets. `scan.py` writes checkpoint JSONs including rejected candidates and diagnostics into `run/`. Each simulation can be resumed without redoing completed checkpoints. Any mixed or tilted spot checks are written to `run-asymmetric/` and are not plotted as part of the pure model.

## Analytically guaranteed uniform regions

The faint shading marks sufficient bounds, not phase boundaries fitted to the samples.

- For saturated down spins as a reference, let \(\mathbf u=\mathbf n+\hat z\), \(w=u_z\in[0,2]\), and \(|\mathbf u|^2=2w\). Periodicity removes the constant–gradient DMI term. Completing the exchange–DMI square yields a lower bound of \(-w-w^2/2\). Adding the relative onsite energy gives \((h-2a-1)w+(a-1/2)w^2\). It is nonnegative at all \(w\) when \(h\ge\max(2,2a+1)\).
- For any uniform minimizer with vertical component \(z_0\), the Rashba DMI integrates to \(-2\langle (n_z-z_0)\nabla\!\cdot n_{xy}\rangle\). On the periodic cell \(\|\nabla\!\cdot n_{xy}\|_2\le\|\nabla n_{xy}\|_2\). Completing the square against the in-plane exchange term bounds it below by \(-2\langle(n_z-z_0)^2\rangle\). The onsite cost is at least \(a\langle(n_z-z_0)^2\rangle\) for \(a\ge2\), hence a uniform state attains the energy floor there. These bounds need not mark the first point where uniform wins. The bound permits degeneracy at equality.

## Checks in the review snapshot

The spiral-to-triangular energy ordering reverses at \(a=0\) between \(h=0.230\) and \(0.231\), rechecked with oversampled 37-node fits. At \(a=1.50\) the spiral is lower at \(h=1.075\) and square is lower at \(1.10\), with both checked branches at both ends. Neither bracket locates a continuous curve in anisotropy.

At \((a,h)=(0.60,1.30)\) in the separate 5:1 mixed tensor, a three-wave distorted crystal from both nominal square and nominal triangular starts converged around \(f=-0.732543\). Its fundamental reciprocal directions do not have square symmetry. The former square-like comparator was around \(-0.731468\); one new square-start replay did not clear the current residual checks. This covers independent initializations, not all distorted packing or finite-size alternatives. No claim about a general disagreement or a mixed phase boundary follows.

For the tilted model's Fig. 10 example at \((1.3,1.5)\), independent one- and two-charge-cell starts converge to the same triangular packing energy (about \(-0.460391529\)), below the tested distorted two-wave candidate (\(-0.458929634\)) and the uniform and qualified 1-D candidates. This corroborates the example, not Fig. 9's full boundary.

## Higher-resolution packing checks

Following both candidates on nearby parameter cuts resolved two additional **square-to-triangular candidate energy crossings**, in dimensionless units:

| Anisotropy \(a\) | Below: square lower at \(h\) | Above: triangular lower at \(h\) |
| ---: | ---: | ---: |
| 1.42 | 1.230 | 1.240 |
| 1.50 | 1.575 | 1.600 |

Both states clear the residual, grid and independent quadrature checks at all four endpoints. The square-minus-triangular energy differences are respectively −6.62 × 10⁻⁶ and +2.05 × 10⁻⁵ at \(a=1.42\), and −2.10 × 10⁻⁵ and +1.35 × 10⁻⁵ at \(a=1.50\), in the model's nondimensional energy density. For these eight states, the energy shifts by less than 1.6 × 10⁻¹⁰ from 41 to 51 Fourier nodes per reference axis. Residuals of the triangular fits at \(a=1.50\) are closer to the acceptance cutoff than those at \(a=1.42\). At \(a=1.50\) the checked sequence with increasing field is spiral, square, then triangular. This is candidate ordering over local cuts, not a continuous line or proof against an untested competing state.

Several higher-field fits fail the tangent or grid checks and remain unresolved. In the tilted model the Fig. 10 example remains triangular; two additional tilted points lack a qualified 2-D result and do not resolve a crossing. The mixed Fig. 8 discrepancy also remains unresolved. No complete new mixed or tilted phase diagram is claimed.
