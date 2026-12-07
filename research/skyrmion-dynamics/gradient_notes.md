# Temperature gradient: drift with winding intact

Heating the whole film and putting a gradient across it are different tests. Uniform heating samples random motion and sometimes collapse; in this periodic pilot, a gradient produced a reproducible drift **toward the locally hotter side**. Reversing the gradient reversed that y motion in all ten primary seed triplets. We did not resolve a systematic cross-gradient deflection in this run. No skyrmion lost its winding.

## Setup and measurement

We used the same nearest-neighbor reference Hamiltonian and 3 μB moment as the thermal survival pilot. A 36 × 36 triangular, fully periodic monolayer at a fixed perpendicular bias of 4 T starts from the zero-temperature relaxed skyrmion. The prescribed local bath is $T(y)=25$ K $\pm 12$ K $\sin[2\pi(y-y_0)/L_y]$, where y₀ is the initial core coordinate and Lᵧ is the transverse period. This bath spans about 13–37 K, is smooth at the periodic seam, and starts with a local gradient magnitude about **8.89 K/nm** along y. The matched uniform bath is 25 K everywhere. These are deliberately steep model gradients on a nanoscopic lattice, not device calibrations.

Each atomic site has a Langevin noise amplitude proportional to √T(yᵢ), and all other terms stay fixed. An individual spin experiences the temperature of its lattice site, not a bath that follows the skyrmion. The same Gaussian draws drove forward, reverse, and uniform protocols within each seed triplet, with a shared predictor/corrector draw. Within the four refinement triplets, two consecutive 1 fs Brownian increments form each 2 fs increment. These are matched counterfactuals, not independent replicates across conditions and resolutions.

Track the circular centroid of the squared out-of-plane magnetization deficit in each primitive coordinate. Unwrap each coordinate between successive 1 ps samples and convert to physical x/y using the lattice vectors. The final center is scored only if the trajectory never lost a valid Q ≈ −1 core; loss uses |Q| < 0.5 sustained across observations spanning 2 ps. Use a 32 ps total simulation and a 30 ps ascertainable loss-onset window; survivors are right-censored. The figure shows a handful of individual sampled trajectories behind the ensemble mean, paired endpoint contrasts, and confidence intervals over seed triplets. Path samples are not interpolated into physical spin dynamics.

## Results after 32 ps

| Condition | Mean Δx across gradient (nm), 2 fs | Mean Δy along physical y (nm), 2 fs |
| --- | ---: | ---: |
| Forward gradient (hotter at positive y) | −0.012 | +1.249 |
| Reversed gradient (hotter at negative y) | +0.296 | −0.891 |
| Uniform bath | +0.094 | +0.226 |

The paired, gradient-odd estimate (forward − reversed)/2 is **+1.070 nm** along y (95% Student-t interval **+0.963 to +1.177 nm**) and **−0.154 nm** along x (**−0.333 to +0.025 nm**), over ten independent seeds. The uniform bath's finite sample showed some mean motion; the paired contrast is more informative than assuming a particular control's mean must be zero.

At 1 fs, the same four initial seeds give a gradient-odd y response of **+1.033 nm** (95% interval **+0.809 to +1.257 nm**) and x response of **−0.050 nm** (**−0.473 to +0.372 nm**). The largest matched endpoint coordinate difference is 0.01635 nm. Compare individual equal-seed runs for step convergence; these four seeds are a **subset** of the ten, not four more independent samples. Every retained path stayed at Q ≈ −1. With 0 losses in 10 seeds per bath, the two-sided exact 95% upper loss fraction bound is 0.309; absence of losses here does not establish long-term survival. Each interval is component- or condition-wise, without a multiplicity correction.

## What it does and does not say

This is one atomistic model with prescribed stochastic bath temperatures, not a coupled heat-transport model. It does not separate thermomagnonic, entropic, and stochastic contributions, include thermal-electron torque, or demonstrate a universally hotward drift. Larger lattices, weaker gradients, alternative center estimators, longer windows, and an open-strip comparison are the next tests. An open strip would add edge deflection and actual loss channels absent here. See [Kong and Zang](https://doi.org/10.1103/PhysRevLett.111.067203) for transverse thermal-gradient motion in an insulating model and [Qin et al.](https://doi.org/10.1103/PhysRevB.106.024415) for competing thermal mechanisms in FeGe. Those are different set-ups, not parameter calibrations.

## Reproduce

From the repository root with the pinned Spirit version, NumPy/SciPy, a C++17 compiler, and matplotlib for the figure:

    export PYTHONPATH=.
    export OPENBLAS_NUM_THREADS=1
    python research/skyrmion-dynamics/gradient_tests.py
    python research/skyrmion-dynamics/gradient_gate.py /tmp/gradient-pilot.json
    python research/skyrmion-dynamics/gradient_plot.py /tmp/gradient-pilot.json /tmp/gradient-dark.svg
    python research/skyrmion-dynamics/gradient_plot.py /tmp/gradient-pilot.json /tmp/gradient-light.svg --theme light

Tests cover the mirror/mean bath identities, straight physical displacement across periodic seams, successful censoring instead of a fictional center after collapse, and bit-identical trajectories when the per-site bath is constant versus the original thermal engine at both steps. [Compact data](results/gradient-pilot.json) contains every Q and center sample, with a single common cadence and six-decimal coordinate precision.
