# Torque validation: drift, deflection, and escape

**Slide conclusion:** a weak signed damping-like torque moves an intact skyrmion; long strong drive can push it out of an open edge. At fixed amplitude, pulse duration and recovery change the observed outcome. The control without an open edge is essential.

## Held fixed

The primary runs use the [audited 48 × 48 triangular reference model](current_report.md); a width control uses 48 × 64. All runs use 4 T static out-of-plane bias, no temperature, damping 0.1, and fixed spin polarization along +y. The primitive x direction is the periodic strip axis; y is the physical perpendicular direction. Both samples are periodic along x. One wraps across the strip and one has open boundaries about 11.07 nm apart. The initially relaxed skyrmion and separate driven background are matched to each boundary prescription. The signs of $B_\mathrm{DL}$ reverse the torque direction at fixed polarization; $B_\mathrm{DL}$ is a coefficient in the damping-like torque, not an applied magnetic field or calibrated current.

## Weak drive and the diagonal track

A +5 mT field-equivalent pulse for 160 ps moved the periodic skyrmion **+0.01468 nm along** and **+0.11349 nm across** the strip, or **+82.63° from +x**. The open sample moved **+0.04662 nm along** and **+0.10866 nm across**, **+66.78°**, with Q still approximately −1 in both. The negative drive reversed both components (periodic −0.01468 and −0.11349 nm; open −0.04662 and −0.10866 nm). This is smooth wall-centroid displacement, not a resolved hop of one atomic site (lattice spacing 0.272 nm). The solver tracks the unwrapped centroid of the squared positive magnetization deficit relative to the separately evolved background. Doubling the periodic +5 mT pulse to 320 ps nearly doubled transverse displacement (0.22705 nm). At 160 ps, +20 mT gave 0.45396 nm across in periodic geometry (82.63°) and 0.43398 nm in the open strip (66.34°). Widening from 48 to 64 rows barely moved the periodic +5 mT angle (82.63° in both), but shifted the open angle from 66.78° to 81.54°. This boundary-dependent difference weakens as the edge is moved farther from the skyrmion. These angles are measured relative to the simulated strip axis, not to a calibrated electric-current direction in a physical device.

The numerical direction is supported by a separate **rigid continuum projection** on the relaxed periodic state. Write $G=4\pi Q$, $D_{ij}=\int\partial_i\mathbf{s}\cdot\partial_j\mathbf{s}\,dA$, and $I_i=\int\mathbf{p}\cdot(\mathbf{s}\times\partial_i\mathbf{s})\,dA$. With the code's signed LLG convention the translation equation, neglecting spatial variation of the shape and boundary forces, is $G\hat{\mathbf z}\times\mathbf{v}+\alpha D\mathbf{v}=\gamma B_\mathrm{DL} I$. Here $D_{xx}=15.654$ and $G=-12.566$. The fourth-order spatial estimate predicts **82.90°** and **0.00070889 nm/ps** across the strip; direct LLG gives **82.63°** and mean **0.00070930 nm/ps** over the positive pulse. A second-order spatial estimate gives **83.30°**. This is a useful weak bulk comparison, not a proof that a single angle applies during strong deformation or near the edge.

## Changing the strong pulse length

At +1 T field-equivalent amplitude, the open track at 24 ps pulse + 20 ps recovery retained Q ≈ −0.99945. In the independently reproduced 60 ps baseline, the open texture was lost while the periodic texture retained Q = −1. At 36 ps drive the open trajectory was neither an intact initial skyrmion nor recovered background after 20 ps: Q ≈ −0.438 and a residual core was still trackable. After 40 ps drive, 20 ps of recovery gave Q ≈ −0.022, but the strict background-matching criterion had not yet passed. With 80 ps of recovery the 24 ps pulse still retained the texture (Q ≈ −0.99988); the 36 ps pulse instead gave delayed edge escape. At shutoff Q ≈ −0.684; |Q| fell below 0.5 between 48 and 50 ps total, or 12–14 ps after shutoff, at both 2 and 4 fs timesteps. The final Q was within 5×10⁻⁹ of zero, signed outward charge was approximately −1, and no interior charge branch-slip was detected. After 40 ps of drive the crossing was earlier (36–38 ps total) and the 80 ps recovery returned to the driven-background reference. None of these discrete tested durations is a switching threshold.

The signed boundary-flux audit is separate from the centroid result. Through the 60 ps open trajectory, $\Delta Q$ is balanced by the opposite of the oriented outward charge flux; this is continuous charge leaving the finite domain, not inference of an unseen bulk unwinding. In the periodic run there is no open side flux. The published-duration baseline is checked at 4/2/1 fs; new weak transport and 24 ps open retention are explicitly checked at 4/2 fs. Full 2 ps sampled records can be generated from source; the compact record retains 8 ps samples, switches, endpoints, and any half-charge bracket. “First observed |Q| < 0.5” is a bracket, not the end of recovery or a general lifetime.

## Scale context and limits

[Woo et al.](https://doi.org/10.1038/ncomms15573) studied a different multilayer, Pt/CoFeB/MgO. Their reported current-density range around $1.3$–$1.6\times10^{11}$ A/m² and their model values $\theta_\mathrm{SH}=0.08$, $M_s=9\times10^5$ A/m, and 0.8 nm magnetic thickness give about 4.8–5.9 mT for the standard $\hbar\xi_\mathrm{DL}j/(2eM_st_F)$ estimate, **for that parameter set**. This is a reason to show a 5 mT weak comparison, not a calibration to the reference monolayer. The 1 T equivalent torque is deliberately strong to resolve a mechanism on picosecond time scales. The model omits Joule heating, Oersted field, field-like torque, material-specific current distribution, and finite rise time. The static bias never changes.

## Reproduce

From the checkout root, with the pinned Spirit Python dependency, NumPy, and a C++17 compiler:

```sh
export PYTHONPATH=.
export OPENBLAS_NUM_THREADS=1
R=research/skyrmion-dynamics
python "$R/flight_torque.py" /tmp/flight-torque /tmp/flight-torque-study.json --workers 2
python "$R/flight_torque_checks.py" /tmp/flight-torque-study.json "$R/results/current-pulse-study.json"
python "$R/flight_torque_plot.py" /tmp/flight-torque-study.json "$R/results/current-pulse-study.json" /tmp/torque-dark.png
python "$R/flight_torque_plot.py" /tmp/flight-torque-study.json "$R/results/current-pulse-study.json" /tmp/torque-light.svg --theme light
```

The existing [dark/light motion renderer](current_render.py) shows the tested 60 ps open and periodic snapshots with physical simulation time and Q. The new graphic combines current measurements and numerical controls, without replacing the original motion replay with interpolated spin frames.
