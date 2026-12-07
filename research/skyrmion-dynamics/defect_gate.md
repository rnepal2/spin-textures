# E6 · Pinning and collapse are different tests

A skyrmion can be pinned in place **without changing its winding**. Its resistance to collapse is a different measurement. In this model, the same weak-anisotropy patch that pins the skyrmion also raises the field at which the *relaxation protocol* leaves the metastable state. The result does not imply that defects generally protect against annihilation.

## Separate controls for confinement and a local defect

In [E5's clean-strip comparison](BARRIER_GATE.md), increasing the width from 36 to 72 rows at fixed length (48 sites, periodic along the strip) raised the 4 T **edge-escape** barrier from 28.474 to 30.991 meV and the distinct **interior-collapse** barrier from 35.490 to 37.682 meV. The two physical widths are approximately 8.24 and 16.72 nm between the outermost rows. These are stationary paths with no engineered defect. The width dependence includes changes in the common initial skyrmion and the canted edges; the barrier difference is not attributable to a change in one saddle alone.

For the **local defect** test, use periodic boundaries along both axes so there is no edge-escape route. Keep the [reference Hamiltonian](PHYSICAL_MODEL.md) unchanged except for the local axial anisotropy. At a site a distance \(r_i\) from the center, add \(\delta K_i(1-s_{iz}^2)\), where \(\delta K_i=\Delta K\exp[-r_i^2/(2\sigma^2)]\), with shortest triangular periodic distance, \(\sigma=0.85\) nm and \(\Delta K=0,\ ± 0.25\) meV. This term is zero for the uniformly up-polarized reference so energies are directly comparable. The patch is synthetic, not a fit to a particular chemical impurity. Its center is a plaquette center; length scales are not a count of atomic defects.

| 4 T experiment | Clean | Soft patch (−0.25 meV peak) | Hard patch (+0.25 meV peak) |
|---|---:|---:|---:|
| Relaxed *centered* excitation energy relative to clean skyrmion | 0 | −10.5418 meV | +10.3808 meV |
| Lowest two tangent curvatures | approximately zero | +0.01048 meV each | −0.01167 meV each |
| Centered state | Translation nearly flat | Local pinned minimum | Stationary but unstable to translation |

The two soft/hard curvatures have more than 0.9994 overlap with the two-dimensional tangent subspace spanned by finite-difference translation directions. Clean skyrmions starting 1.088 and 2.448 nm away stay at those offsets under relaxation and agree in energy to roundoff. For the soft patch, both converge to within 0.001 nm of the center with \(Q=-1\). A rigid offset scan explains the sign: locally reduced anisotropy favors the wall's in-plane spins. It measures an energy shift along prescribed translations, **not** a de-pinning saddle, force threshold, or lifetime. A symmetric relaxation can keep \(Q=-1\) at the hard-patch center even though it is not a local minimum; the curvature audit catches that false pinning result.

## How the collapse check differs

Beginning independently in each verified 4 T minimum, raise the perpendicular field and relax with the same local minimizer. In both sizes:

| Field-continuation case | Last retained \(Q=-1\) | First relaxed to uniform \(Q=0\) |
|---|---:|---:|
| Clean | 8.40625 T | 8.43750 T |
| Soft patch | 9.15625 T | 9.18750 T |

The two brackets are separated by 0.75 T when comparing corresponding endpoints. At each retained endpoint the lowest tangent curvature is positive (clean 0.000500 meV, soft 0.02480 meV). The hard patch was not continued from its unstable center. Results survive the tested box enlargement and smaller field step (48² at 0.5 T, 64² at 0.25 T, then binary refinement to less than 0.05 T). The clean bounded outcome touches the [different Spirit optimizer's](FIELD_GATE.md) clean 8.43750–8.46875 T bracket. The difference is a reason to treat all endpoints as **numerical relaxation outcomes from particular seeds**, not an exact spinodal or measured switching threshold. Optimizer steps are not elapsed time. No minimum-energy defect-annihilation path, de-pinning barrier, or thermal lifetime is claimed.

The next defect-focused check would optimize a *new* annihilation saddle on the patch model (separately from an intact escape/de-pinning path), repeat at a second patch size and depth, and test edge+defect interaction in a strip. The same isolated synthetic defect in a periodic box cannot answer those questions. For experimental/computational precedent see [Hanneken et al.](https://doi.org/10.1088/1367-2630/18/5/055009), [Lima Fernandes et al.](https://doi.org/10.1038/s41467-018-06827-5), and [Gong et al.](https://doi.org/10.1103/PhysRevB.105.094437).

## Reproduce

Run from the repository root with NumPy and SciPy installed (Matplotlib only for the plot):

```sh
export PYTHONPATH=. OPENBLAS_NUM_THREADS=1
D=research/skyrmion-dynamics
python "$D/defect_checks.py"
python "$D/defect_gate.py" /tmp/defect-48.json --scan
python "$D/defect_gate.py" /tmp/defect-64.json --size 64 --amplitudes 0 -.25 --scan --field-step .25 --shift-sites 0 4
python "$D/defect_plot.py" /tmp/defect-48.json /tmp/defect-plot.png
```

The implementation uses analytic reference bonds, an energy written as a cancellation-free difference from the saturated periodic control, and a site-wise stereographic chart with L-BFGS. Independent finite-difference checks cover the patch gradient, chart derivative, and Hessian mode curvatures. A periodic circular center prevents a seam crossing from corrupting core position. The acceptance thresholds are max tangent residual below \(7\times 10^{-6}\) meV per site and charge within \(10^{-6}\) of the classified integer, with an additional saturated-state check for loss. The stored runs are [48² results](results/defect-48.json) and [64² results](results/defect-64.json).
