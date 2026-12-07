# E2 · Field stability on the triangular reference lattice

## What this establishes

Using the effective nearest-neighbor reference model, (Q=-1) survived zero-temperature continuation at **8.43750 T**; restarting from that lower-field state at **8.46875 T** relaxed to the uniform (Q=0) state. The same numerical bracket was obtained with periodic **64², 128², and 256²** lattices, with (a=0.272) nm held fixed. A 0.25 T instead of 0.50 T coarse spacing gave the same bracket on 64². An alternative site-centered seed also gave the same bracket; this does not prove that the two seeds followed distinct branches.

The lower endpoint has a positive lowest constrained Hessian eigenvalue, about (2.25\times10^{-4}) meV on 64². At 4 T the softest eigenvalue is nearly zero on that lattice; numerical energy curvature is compatible with an extremely soft mode. Do not infer pinning strength from that tiny value. The upper endpoint is a **relaxation outcome**, not direct proof that every metastable solution has disappeared. Locating the saddle-node itself would require tracking the soft mode and nearby saddle through the bifurcation, preferably via pseudo-arclength continuation.

This is not an equilibrium phase boundary, lifetime, threshold measured in a real film, or a dynamic pulse threshold. It also does not validate the full nine-shell fcc-Pd/Fe/Ir model used in the separate article illustration.

## Cross-engine checks

[Spirit 2.2.0](https://github.com/spirit-code/spirit/tree/e82250d3b14411c2c2fa292d143f13e3e111ad8c) (revision e82250d3b1441) and the independent NumPy evaluator used identical random spin states. On each of a 9×7 open grid and 9×7 periodic grid we compared exchange, DMI, anisotropy and Zeeman in isolation and all together. Maximum energy discrepancy was below (2\times10^{-8}) meV/spin. Largest tangent directional derivative discrepancy was (4.27\times10^{-4}) meV using symmetric, normalized perturbations and Spirit's single-precision total-energy accessor; checked tolerance (5\times10^{-4}) meV. Positions also matched after mapping Spirit's native −30° orientation to the reference frame. Spirit's inverse Néel enum gives the reference sign; using the other enum failed the isolated DMI check.

Continuation uses Spirit L-BFGS on the spin spheres, each prior retained state as the restart, and independent charge, energy and tangent residual diagnostics. The nominal minimizer tolerance is (10^{-7}); the reference rejects residuals above (2\times10^{-6}) meV. LBFGS iterations are **not** elapsed time.

## Reproduce

Use a Linux x86-64 Python environment, then run from the repository root:

```bash
python -m pip install -r research/skyrmion-dynamics/requirements-field-gate.txt
export PYTHONPATH=.
export OPENBLAS_NUM_THREADS=1
f=research/skyrmion-dynamics/field_gate.py
python "$f" comparison.json
python "$f" n64.json --size 64 --modes
python "$f" n128.json --size 128
python "$f" n256.json --size 256
python "$f" n64-fine.json --size 64 --step .25
python "$f" n64-site.json --size 64 --offset 0
```

The small JSON record in [results](results/field-continuation.json) preserves the run diagnostics. Use the independent unit tests with `python -m unittest discover -s tests`. See the [reference Hamiltonian](PHYSICAL_MODEL.md) for units and bond conventions.

## Timed field step versus a relaxed state

The matched pulse experiment starts from the **same relaxed 4 T state** on a 64² periodic lattice. Spirit SIB applies a step to the stated field, holds it for 16 ps, and returns to 4 T for 10 ps. These deterministic runs use 0 K, no spin torque and a chosen damping `α = 0.1`. A 4 T no-step control retains the charge. The dynamic protocol is intentionally abrupt and therefore not equivalent to a slow sweep of the *same* field. The pulse amplitude is not a threshold search; do not generalize across ramp times, durations, damping, geometry or other material parameterizations. The saved time resolution is 0.2 ps; it sets the precision of the displayed event bracket.

Run any single case separately, e.g.:

```bash
python "$f" pulse-8T-1fs.json --pulses --pulse-field 8 --pulse-step .001
```

Regenerate the page's small data file from the stored continuation runs with
`python research/skyrmion-dynamics/export_field_summary.py`. The geometry demo
still uses its original analytic profiles; the field results are reported separately.

| Step from 4 T | Outcome after return to 4 T | First charge change after the step |
| --- | --- | --- |
| no step | Q = −1 | none |
| 6 T | Q = −1 | none |
| 8 T | Q = 0 | 1.6–1.8 ps |
| 9 T | Q = 0 | 1.4–1.6 ps |

The three nontrivial steps agree at 2, 1 and 0.5 fs. The **8 T** result is particularly useful: quasistatic continuation found a locally retained state there, while the abrupt step from 4 T erased winding. A sudden step and a relaxed state probe different parts of the energy landscape. This comparison does not determine the switching threshold for every ramp or pulse. See [pulse metadata](results/field-pulses.json) and [traces](results/field-pulse-traces.csv), with energy computed independently relative to the uniform state at each field. Spin norms and nonincreasing energy between field steps were checked. A zero-damping energy-conservation test and atom-level trajectory export are not included in this gate.
