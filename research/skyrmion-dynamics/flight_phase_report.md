# Does a square seed stay square if the cell can shear?

**Not always, at the published mixed-DMI point.** At `(A_s J/D², HJ/D²)=(0.6,1.3)`, the unbiased square seed without perturbations stayed in the orthogonal, two-leading-wave-pair state even with the full affine cell free. Adding a reproducible 0.002 rms spin perturbation to the same unbiased seed gave a skew cell with **three** leading reciprocal-wave pairs and lower energy by **0.0010753433** in units of D²/J. Two distinct biased square initializations with the same perturbation also reached this lower state, using equivalent acute/obtuse primitive basis choices. Comparing seed names is not comparing phases.

This changes what we can say about the earlier Fig. 8 mismatch: **shear plus a symmetry-breaking start did not recover a lower-energy square phase under this solver. It let a square seed access a known lower-energy three-wave candidate.** The lower candidate is the same energy as the best previous rectangular SkX result to about 6×10⁻¹³, not a fourth phase or new minimum. Our zero-noise result does show how the square solution can remain numerically accessible. These calculations do not diagnose the published solver or prove its state globally unstable.

## Model and checks

We used [Güngördü, Nepal et al., Phys. Rev. B **93**, 064428](https://doi.org/10.1103/PhysRevB.93.064428), specifically Eq. 3, Fig. 8 and App. E. With length J/D and energy density D²/J, the onsite energy is `a n_z² + h n_z` and exchange has coefficient 1/2. The first two DMI columns at D_R/D_D = 5 are `[[0,4],[-6,0],[0,0]] / sqrt(26)`. Here D = sqrt(D_R² + D_D²), not D_R; the signs and coefficient check against the previous rectangular evaluator. No atomistic energy, barrier, tesla or time unit enters this model.

In reference coordinates, use arbitrary physical derivative coefficients A such that `∂_i^lab n = sum_j A_ij ∂_j^ref n`. The cell-vector matrix is A⁻ᵀ times the rectangular reference cell lengths. If G is the derivative Gram matrix and M the DMI contraction, the spin-fixed variable-cell term is `0.5 tr(A G Aᵀ) + tr(A M)`. We solve its analytic minimum `A = −Mᵀ G⁺`, accepting only regular two-dimensional cells; this is more flexible than just rotating a rectangle or changing the two lengths. At fixed optimal A the spin gradient is the spectral Euler gradient; directional finite differences check the envelope calculation. A physical reflection changes charge sign only when the basis orientation reverses.

The primitive comparisons used 25 → 37 → 49 Fourier grids. We require success from the optimizer, last-grid energy change below 10⁻⁶, final tangent residual below 3×10⁻⁶, maximum adjacent angle below 0.9 rad, small spectral tail, well-conditioned A and affine residual below 10⁻⁹. Tracking integer charge early does **not** distinguish square from triangular packing; the Fourier pairs and physical cell metric are independent diagnostics.

| Mixed-DMI setup | $f J/D^2$ | Cell angle | Leading reciprocal pairs | Strict pass? |
| --- | ---: | ---: | ---: | --- |
| Unbiased square seed, no noise | −0.731467636571 | 90.00° | 2 | yes |
| Same square seed + weak noise | −0.732542979846 | 64.84° | 3 | yes |
| Two other square biases + weak noise | −0.732542979847 / −0.732542979842 | 115.16° / 64.84° | 3 | both |
| Two SkX seeds, nominal orientation 0° | −0.732538960789 (both) | ≈90.00° | 3 | both |
| Doubled-x square seed at 45° | −0.732542979823 | 50.31° | 3 | no: tangent residual 6.34×10⁻⁶ |
| Doubled-x SkX seed at 45° | −0.732542970616 | 79.75° | 3 | no: residual 1.15×10⁻⁵ and optimizer cap |

The doubled cells used 49 → 65 grids and a larger symmetry-breaking seed. Their endpoint energies approach the lower branch but **do not pass** the full convergence gate, so they corroborate rather than certify the ordering. Angles depend on basis choice, especially in doubled cells; they should not be interpreted as a symmetry classifier in isolation. The wave vectors and powers are in [the compact run file](results/flight_phase_affine.json).

## Separate tilted-symmetry witness

At the **Fig. 10** example `(a,h)=(1.3,1.5)`, with tilt arctan(0.1), the two primitive seed types converged to three-wave configurations of energies −0.460391529 and −0.460391515, both strictly passing. These are below the restricted circular-cone witness (−0.445013508) and analytic uniform state (−0.432692308). The y-coplanar winding candidate cannot beat uniform at that point. This supports a SkX candidate at the **one** example location, not a map or proof against arbitrary conical/spiral states. The distinct Fig. 11 cone witness remains in [PHASE_REFERENCE](PHASE_REFERENCE.md).

## Reproduce

From the repository root, use one or two concurrent processes maximum:

```sh
D=research/skyrmion-dynamics
mkdir -p /tmp/phase-affine
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=".:$D"
python "$D/flight_phase_affine_test.py"
for k in SC SkX; do
  for bias in -.55 -1.35; do
    python "$D/flight_phase_affine.py" "/tmp/phase-affine/$k-$bias.json" --kind "$k" --bias "$bias"
  done
  python "$D/flight_phase_affine.py" "/tmp/phase-affine/$k-double.json" --kind "$k" --repeats 2 --orientation 45 --noise .012 --ns 49 65
  python "$D/flight_phase_affine.py" "/tmp/phase-affine/$k-tilted.json" --kind "$k" --model tilted_atan_0p1 --a 1.3 --h 1.5
done
python "$D/flight_phase_affine.py" /tmp/phase-affine/SC-Eq8-unbiased.json --kind SC --bias 0 --noise 0
python "$D/flight_phase_affine.py" /tmp/phase-affine/SC-Eq8-noisy.json --kind SC --bias 0 --noise .002
python "$D/flight_phase_compile.py" /tmp/phase-affine-compiled.json /tmp/phase-affine/*.json
python "$D/flight_phase_plot.py" /tmp/phase-affine-compiled.json /tmp/phase-affine.svg --theme dark
```

For a full reproduction, obtain the original solver settings and archived phase assignments if available, then resolve the larger-cell candidates and compare a blind mesh around Fig. 8 with independent starts. This is an equilibrium **candidate-energy** test; it does not measure skyrmion lifetime or a response to external driving.
