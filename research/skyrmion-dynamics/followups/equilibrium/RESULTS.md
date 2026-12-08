# Pure Rashba at the paper's square-cell example

**The square crystal was lowest among our converged candidates at the published example, even starting from a triangular seed.** This checks the texture in Fig. 5 of [Güngördü, Nepal et al.](https://arxiv.org/pdf/1510.04262#page=5), at anisotropy a=1.50 and field h=1.40. The claim is about a zero-temperature continuum model in units of D²/J, not about a particular material, pulse-induced collapse, or a complete phase diagram.

| Candidate at h=1.40 | Energy density |
|---|---:|
| Analytic homogeneous tilt; restricted coplanar spiral and constant-angle cone did not beat it | −0.3266666667 |
| Smooth free-profile 1D spiral, three starts over 65→129→257 nodes | −0.3294548463 |
| Primitive square cell, two biased starts over 25→37→49 nodes | **−0.3314701528** |
| Square packing reached from triangular seed, diagonal two-charge cell (65²) | −0.3314701492 |
| Same diagonal two-charge state integrated at 131² | −0.3314701346 |

The latter texture exhibits two nearly equal, orthogonal leading Fourier pairs, one net charge per square primitive cell, and two charges in the chosen computational cell. It is not a competing triangular phase just because it started as one. The final max tangent residual is 1.61×10⁻⁶; its 49²→65² refinement changes the energy by 1.05×10⁻⁷ and integration on the 131² mesh changes it by 1.46×10⁻⁸.

Why check quadrature? An ordinary triangular initialization at fixed collocation found a formally lower energy on some coarse grids, but the same rough state was substantially **higher** with finer spatial integration. Even at 81² it retained >1% high-mode spectral weight and failed the stationarity gate. At 49² the alternate nominal SkX route had native −0.33200678 and fine-integration −0.32236143. Comparing coarse raw candidates would get the ordering backwards. A separate bandlimited, oversampled minimization starting from the triangular seed resolved that problem by finding the square packing, though the numerical convergence claim belongs to its independent 49²→65² replay.

The new 1D state explains why even a simple shortlist has to include general spiral profiles: restricting the spin paths to a circular cone or a coplanar full turn would incorrectly equate the best checked 1D state with the uniform comparator here. Its period at h=1.40 is about 13.36 J/D. The Hessian analytic cross-check is in SCOPE.md.

The accompanying field cut fixes a=1.50. Included solid points passed per-run numerical checks; no cell is assigned a ground-state phase solely by the graph or from a candidate that failed. Next, repeat classification with oversampled 2D seeds and larger domains at more anisotropies, particularly near a published energy crossover. No continuous boundary from this cut, and no global energy lower bound over all admissible textures, is claimed.

**Independent commensurability control.** In addition to the diagonal two-charge cell, a twice-as-wide periodic cell with a symmetry-breaking spin perturbation re-converged to the same square packing. After 81²→97² refinement and strict final polishing its energy was −0.33147015173149; independent 195² integration gave −0.33147014862586; max tangent 1.53×10⁻⁶. The result agrees with the accepted primitive cell to about 1.1×10⁻⁹ in D²/J. This check addresses a particular longer modulation direction, not arbitrarily large cells.

For the complete tested h cut (five fields between 1.25 and 1.55, four 2D starts per field, 20 adaptive grid ladders), the square candidate passes at least one start and has lower energy than the relaxed 1D state at each point. At the two lowest fields only one of the two square bias starts passed, and all raw three-wave-start candidates on the standard grid failed the strict gate across the cut. The stronger independent oversampled recovery is specific to the central example.
