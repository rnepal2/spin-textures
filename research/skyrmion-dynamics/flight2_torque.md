# Spin torque: translation, deflection, and escape

This gate isolates a deterministic, signed damping-like spin–orbit torque. It does **not** simulate a change in applied magnetic field, thermal activation, or the heating caused by an electrical pulse. Start from a separately relaxed skyrmion and background for each geometry, hold the same perpendicular 4 T bias throughout, and apply
`F = γ[s × (∂H/∂s)/μ + B_DL s × (p × s)]` followed by the explicit Gilbert solve
`ds/dt = [F + α s × F]/(1 + α²)`.
The polarization is +y, α = 0.1, and (B_mathrm{DL}) is a signed field-equivalent coefficient. The coefficient's unit is Tesla; it is not an applied field and is not a calibration to amperes per square metre in fcc-Pd/Fe/Ir(111). The [prior underlying gate](flight_torque.md) documents the conversion scale for a *different* material and the rigid-motion benchmark.

## What is measured

- Both signs of 5, 20, 50, 100, 200, 500 and 1000 mT, plus a no-torque control. The pulse lasts 80 ps with 24 ps after shutoff, under matched 48×48 periodic, 48×48 open, and 48×64 open boundaries. Each sample wraps longitudinally; only the periodic control also wraps across the strip.
- Spin dynamics are RK4 at 4 fs, with selected cases repeated at 2 fs. Geometry and observation cadence are 1 ps. The control for the width of the open strip moves both edges farther from the initially centered core.
- Velocities are least-squares slopes of the unwrapped core centroid in physical x/y, using 6–18 ps and separately 20–60 ps. Fits are withheld if the core is missing or `|Q + 1| > 0.05` anywhere in the interval. These are **interval** velocities, not instantaneous vectors or guaranteed steady states. The centroid can move by a fraction of the 0.272 nm lattice spacing without an individual atomic spin hopping. Direction is measured from +x, the strip axis; the data preserve the signed angles and the chart rotates the negative-drive angles by 180° for comparison, not to imply both trajectories have the same sign.
- Winding comes from oriented triangular solid angles. The outward charge is separately computed using triangles on the open sides in space–time; (Q(t)-Q(0)+Phi_mathrm{out}) tracks any change not accounted for by edge flux. A final (Qapprox0) counts as erasure only when the remaining spins also match the separately evolved background criterion. A half-charge bracket indicates observation cadence, not a lifetime or a completed recovery.
- Periodic strong-drive sentinels extend to ±3 T field-equivalent, with different pulse lengths or timesteps selected to check whether an observed behavior is a numerical artifact or a robust result *in this model*. They are not a search for a universal threshold. The accompanying data distinguish the driven background and core's minimum m_z, so a strongly driven background is not silently read as a single skyrmion.

## Transport in the periodic sample

The positive periodic 6–18 ps speeds at 5, 20, 50, 100, and 200 mT were **0.712, 2.847, 7.118, 14.238 and 28.489 m/s**. The signed positive angles are approximately +83.00° from the strip's +x direction in that early window; the reversed pulses give approximately −97.00°, i.e. they reverse both Cartesian displacement components. At ±1 T field equivalent the periodic early speeds were about 144.70 m/s and both runs still retained Q = −1. By the end of 80 ps at +1 T, the unwrapped displacement was 1.54 nm along the strip and 11.53 nm across it, with Q = −1. Transverse travel at this amplitude is comparable to the sample's full cross-strip extent; the same displacement cannot happen in an open strip without strong boundary interaction.

## How an edge changes the outcome

For +5 mT in the later 20–60 ps window, the angle is **82.87°** periodic, **74.68°** in the open 48-row strip and **82.32°** in the open 64-row strip. Speeds are approximately 0.715 m/s in all three, so the narrow strip mainly changes the direction in this test. At +200 mT, the 48-row open skyrmion moves **0.924 nm along** and **2.139 nm across** by pulse end, compared with **0.303 nm along** and **2.270 nm across** in the periodic cell. A contour can drift nearer to an edge without immediately losing its winding.

At ±1 T in the 48-row open strip, `|Q|` falls below 0.5 at **36–37 ps** versus **49–50 ps** in the 64-row strip, and both systems return to their driven-background reference by the end of post-pulse recovery. Signed outward charge is approximately −1, the charge balance closes at ~10⁻¹⁵, and no interior branch slip is detected. At ±0.5 T, the narrow strip reaches half charge at **76–77 ps** and has Q ≈ −0.096 after 24 ps with the torque off. However, the core still has negative m_z and a large local background discrepancy: **partial escape is not sufficient to call complete erasure**. With recovery extended to 120 ps, the 48-row geometry first meets the background criterion at t = 115 ps (35 ps after shutoff) for both torque signs. In contrast, the 64-row open strip retains a skyrmion through the full recovery of the same pulse. The sign and width controls distinguish edge escape from a geometry-independent torque threshold.

## Stronger torque without an open edge

The periodic stress tests at ±1.5, ±2 and ±3 T field-equivalent ×60 ps retained Q = −1 throughout the sampled trajectory and after recovery. In the +3 T case the skyrmion moved 31.03 nm transversely (unwrapped across periodic seams); the down-core area changed by up to 6.02 nm² during the pulse. The 60 ps result agreed at 1, 2 and 4 fs for +3 T. Extending +3 T to 120 ps gave 62.09 nm unwrapped transverse displacement at both 2 and 4 fs, still with Q = −1 and no sampled branch slip. The driven background itself transiently reached minimum (m_z=0.85). Therefore, even strong distortion is not synonymous with bulk collapse. These extreme torque coefficients demonstrate an isolated model mechanism, not a realistic current prescription; the observations do not bound an experimental switching current. The separate field and thermal protocols need not have the same outcome.

## Comparison with experiment

[Jiang et al.](https://doi.org/10.1038/nphys3883) directly measured transverse motion and separated pinning-dominated creep from steady flow. Our defect-free deterministic drift has no creep regime. [Litzius et al.](https://doi.org/10.1038/s41928-019-0359-2) measured the joint context of drive and temperature; [Steady motion of 80-nm-size skyrmions in a 100-nm-wide track](https://doi.org/10.1038/s41467-024-49976-6) observed confinement suppressing net deflection, with a small transient transverse excursion. Our strips and textures are considerably smaller, and the comparison is qualitative, not a claim to reproduce those velocities. [A separate experiment on thermal-assisted helicity switching](https://doi.org/10.1038/s41467-024-54851-5) illustrates why spin torque should not stand in for Joule heating. The simplified model also omits field-like torque, current distribution, the Oersted field, finite rise time, and coupling to material-specific temperature/defect models.

The matched replay uses a separate **36 ps** +1 T-equivalent pulse: in the open case `|Q|` falls below 0.5 in the 49–50 ps interval, 13–14 ps after switch-off at 1 ps sampling. It ends at Q ≈ −4.1×10⁻⁹, while the periodic case remains Q = −1. Opposite cut edges of the periodic visualization can show parts of the same wrapping texture.

## Numerical checks

All 65 matrix controls pass the archive checks. At low drive (5–200 mT) the periodic speed per torque varied by less than 0.065%; the largest fractional deviation from sign reversal across all three geometries in that range was below 0.009%. The no-drive centroid moved at most 3.1×10⁻⁶ nm over the 104 ps comparison. The 4/2 fs early speed/angle comparisons and the half-charge timing/endpoint classifications agree for the nine repeated cases. These tests check numerical repeatability in the selected model, not error bars across materials, initial microstates, or pulse electronics.

## Reproduce

From the checkout root with the pinned Spirit build used by the magnetic-field gate, plus NumPy, Matplotlib, Pillow, ffmpeg, and a C++17 compiler:

```sh
export PYTHONPATH=.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R=research/skyrmion-dynamics
W=/tmp/skyrmion-torque-sweep
python "$R/flight2_torque.py" "$W" "$W/study.json" --workers 2
python "$R/flight2_torque_checks.py" "$W/study.json" --out "$W/controls.json" --csv "$W/transport-table.csv"
for theme in dark light; do
  python "$R/flight2_torque_plot.py" "$W/study.json" "$W/torque-$theme.png" --theme "$theme"
done
python "$R/flight2_torque.py" "$W" "$W/movie-observables.json" --group movie --workers 2
python "$R/flight2_torque.py" "$W" "$W/recovery.json" --group recovery --workers 2
python "$R/flight2_torque_checks.py" "$W/study.json" --recovery "$W/recovery.json" \
    --replay "$W/movie-observables.json"
python "$R/flight2_torque_movie.py" "$W/open-48-+1-36ps-4fs-r80.json" \
    "$W/periodic-48-+1-36ps-4fs-r80.json" "$W/matched-replay.mp4"
```

The matched replay compares an open and a fully periodic sample during and after the same +1 T field-equivalent 36 ps pulse. Frames are sampled simulation spin arrays, with physical time and Q. The strip movies use triangular spatial interpolation of the sampled spins' m_z, but do not interpolate dynamics between times.
