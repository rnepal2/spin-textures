# Equilibrium phase track: first continuum benchmark

This is a separate, zero-temperature **continuum equilibrium** calculation in the normalization of [Güngördü, Nepal et al., Phys. Rev. B 93, 064428 (2016)](https://doi.org/10.1103/PhysRevB.93.064428), not the triangular-atomistic 4 T strip study. It supplies reference curves and spot checks for **Figs. 3, 6, and 9**, not reproductions of the full colored phase maps or their phase boundaries. It does not yield a collapse field, saddle, lifetime, or material estimate.

## What was calculated

Use Eq. (3) with lengths in (J/D), mean energy density in (D^2/J), (a=A_sJ/D^2), (h=HJ/D^2), and only the first two normalized DMI tensor columns (no (z) derivative). The potential is (a n_z^2+h n_z), so a positive (h) favors (n_z=-1) in the paper's convention. The code uses unit spins throughout. Pure Rashba and pure Dresselhaus are related by an in-plane spin reflection; their energy references match even though their skyrmion charge signs differ.

- **Uniform.** For (a>0), the analytic minimum is (n_z=-min(1,h/(2a))); for (ale0, hge0), the (-z) direction is a minimum. This reproduces the **uniform-family** aligned/tilted line (h=2a) marked in the paper, not a claim that FM necessarily wins there.
- **Zero anisotropy and field, (a=h=0).** Fourier modes at wave vector (k) have a minimum exchange-DMI eigenvalue (|k|^2/2-lVert hat{D}k/DVert). The lower bound on mean density is (-s_{max}^2/2), with (s_{max}) the largest singular value of the normalized (3	imes2) tensor. A unit-amplitude circular helix along its right singular direction saturates the bound at pitch (2pi/s_{max}). This is a continuum ground-state check where that pitch fits (or in the thermodynamic limit); it doesn't assert a winner for an arbitrary fixed finite cell.
- **Coplanar spiral reference.** Write (n_z=-cosphi); let (U(phi)=acos^2phi-hcosphi-f_{mathrm{FM}}ge0), and let (d) be the DMI component favoring winding in that plane. A one-turn periodic solution obeys (phi'=sqrt{2(U+c)}); free pitch minimizes density at (int_0^{2pi}sqrt{2(U+c)},dphi=2pi d), so its density is (f_{mathrm{FM}}-c). To see optimality within this restricted family, use (	frac12phi'^2+U+cge|phi'|sqrt{2(U+c)}); the positive-winding solution saturates the inequality and the DMI contributes (-2pi d) per turn. If the action at (c=0) is already at least (2pi d), no finite-pitch winding in this family beats the uniform reference. The tested coplanar propagation is (x) for pure/mixed, (y) for the tilted tensor (its (x)-direction DMI has a nonzero (z) component, so this coplanar form does not optimize it).
- **Cone witness for the tilted tensor.** Allow the spin to rotate on a circular cone while propagating along (x). For fixed rotation axis (mathbf u) and cone projection (m=mathbf ncdotmathbf u), the optimal signed wave number is (-mathbf ucdothat Dmathbf e_x/D). Minimize the resulting quadratic in (min[-1,1]), then numerically search the axis in the (yz)-plane. This is an upper bound on the equilibrium energy, not a fully relaxed 1-D or 2-D state.

## Results

| Figure and tensor | Exact (a=h=0) energy density | Exact pitch in (J/D) | Restricted winding comparison at (a=0) |
| --- | ---: | ---: | --- |
| Fig. 3, pure Rashba or Dresselhaus | -0.500000 | 6.283185 | x-cycloid ends at (h=pi^2/16=0.616850) |
| Fig. 6, Rashba:Dresselhaus = 5:1, (D=sqrt{D_R^2+D_D^2}) | -0.692308 | 5.339681 | x-cycloid ends at (h=(pi^2/16)(36/26)=0.854100) |
| Fig. 9, tilted Rashba, (	heta=arctan(0.1)) | -0.500000 | 6.283185 | y-cycloid ends at (h=(pi^2/16)(1/1.01)=0.610743); it does not represent the x-cone |

At (a=0,h=0.6), the pure Rashba cycloid has density (-0.607578) vs. (-0.600000) uniform, and an optimized pitch of (10.1062). The growing pitch is why holding a cell fixed gives an unreliable comparison near loss of a winding branch. At the parameters of the tilted in-plane spiral example in **Fig. 11**, (a=1.5,h=1.0), the optimized (x)-cone has density (-0.17912798) vs. (-0.16666667) for tilted uniform. This independent witness rules out uniform as the minimum there; it does not rule out other spirals or 2-D competitors.

## Reproduce and extend

From the repository root, install the existing [research numerical dependencies](requirements-field-gate.txt) (only NumPy and SciPy are needed here):

```sh
OPENBLAS_NUM_THREADS=1 python research/skyrmion-dynamics/phase_reference.py \
  /tmp/phase-reference.json
OPENBLAS_NUM_THREADS=1 python -m unittest discover research/skyrmion-dynamics \
  -p 'phase_*test.py'
```

[Result data](results/phase-reference.json) includes exact reference values, 36 samples, and the independent Fourier evaluation on reconstructed 64/128/256-point cycloids and 128-point cones. The maximum 256-point cycloid energy difference was below (6	imes10^{-13}), and the maximum cone energy difference was below (2	imes10^{-15}). That agreement tests sign, pitch, units and numerical reconstruction, not phase completeness.

For full reproduction, initialize SkX and SC as in Eqs. (8)–(9) and relax their periodic cells alongside 1-D SP and uniform. Optimize both cell scales from the exchange and DMI terms as in Appendix E; the dimensionless check at each active optimum is (F_D^mu=-2F_J^mu). Compare converged **mean** energy densities with multiple starting cells and resolution checks near crossings. Figure 3 spans pure Rashba/Dresselhaus symmetry; Fig. 6 adds the 5:1 in-plane anisotropic DMI; Fig. 9 tilts the DMI axis and needs both spiral orientations. The three published maps remain the references until those multi-phase comparisons are done.
