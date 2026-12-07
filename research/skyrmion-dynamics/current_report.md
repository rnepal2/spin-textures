# E4 · Motion is not the same as erasure

At fixed 4 T perpendicular bias, the same idealized torque pulse moved an isolated Néel skyrmion in both samples. A sufficiently strong **model drive** carried it out of the open strip, but it continued through the periodic seam without losing winding. This is a controlled comparison of mechanisms, not a switching-current prediction.

## Signed torque and controls

Use the [audited triangular Hamiltonian](PHYSICAL_MODEL.md) at zero temperature, classical unit spins, and the explicit Gilbert source:

- F = −γ s × B_eff + γ B_DL s × (p × s).
- ds/dt = (F + α s × F)/(1 + α²).

Here α = 0.1, γ = 0.176086 rad/(ps T), p = +ŷ, and the torque is a spatially uniform rectangular pulse. B_DL is a field-equivalent coefficient in a *nonconservative torque*, not an applied magnetic field. The 4 T static perpendicular bias is unchanged throughout. No field-like torque, thermal noise, Joule heating, Oersted field or current distribution is included. There is no implicit appeal to Spirit's spin-transfer parameters.

Both 48 × 48 lattices wrap along the first primitive vector; one also wraps across the strip, while the other has open edges 11.07 nm apart. We use the same initial analytic texture seed, relaxed separately for the two boundaries with the validated Spirit 2.2.0 double build (`e82250d3b1441`). The open sample's background is edge-canted, not uniformly up. Independently propagate the relaxed background under the same SOT and compare to it when assessing recovery. There is no imposed texture motion during the integrations.

## Matched results

| Field-equivalent torque | Open across the strip | Periodic across the strip |
| --- | --- | --- |
| 0 T, 60 ps + 20 ps recovery | Retained, negligible motion | Retained, negligible motion |
| 0.02 T, 120 ps + 20 ps | Retained, +0.326 nm transverse shift | Retained, +0.341 nm transverse shift |
| 0.25 T, 60 ps + 20 ps | Retained, +1.99 nm transverse shift | Retained, +2.13 nm transverse shift |
| 1.00 T, 60 ps + 20 ps | Left through the upper edge; recovered background | Retained, +8.66 nm transverse shift |
| 2.00 T, 60 ps + 20 ps | Left through the upper edge; recovered background | Retained, +18.30 nm unwrapped transverse shift |

At 1 T field-equivalent drive, the open-strip skyrmion approaches the edge with Q still near −1. The squared magnetization-deficit shape aspect ratio reaches about 1.22 while |Q| > 0.5, compared with about 1.007 in the periodic run. At 36.8 ps, the open trace still has |Q| > 0.5; at 37.2 ps, it does not. By 60 ps Q is about −0.000005 and the texture is already close to the driven no-skyrmion control. At 80 ps, |Q| < 2 × 10⁻⁹ and the maximum spin-vector difference from the matched background is below 8 × 10⁻⁵. The periodic texture maintains Q = −1 across the seam and through recovery. A larger drive used here is not a minimum threshold; single perturbations and the two boundary choices do not imply a universal rule.

Charge is the oriented Berg–Lüscher solid angle on the physical lattice. We independently sum the oriented solid angles on side triangles swept by the strip boundaries between each pair of sampled times: the signed outward flux accounts for the open-strip change in Q to about machine precision in this discrete bookkeeping. The periodic boundary has no side triangles, and no integer residual is resolved. This audit can detect an interior branch slip on sampled space-time cells; it cannot exclude a canceling branch pair between frames. Displacement is the unwrapped centroid of the squared positive magnetization deficit; core area uses a separate s_z < 0 cutoff, with a lattice-scale sampling dependence. The aspect ratio is the square root of the covariance eigenvalue ratio of that deficit, not a fitted physical radius. No centroid is reported after the down-core vanishes.

## Why there is no current-density claim

One commonly used continuum conversion is B_DL = ħ ξ_DL j/(2e M_s t_F), with the definition of current density, torque efficiency, saturation magnetization and magnetic thickness all specified. [Woo et al.](https://www.nature.com/articles/ncomms15573) reported breathing-like excitation and translation around 1.3 and 1.6 × 10¹¹ A/m² in Pt/CoFeB/MgO. Substituting their simulation values ξ_DL = 0.08, M_s = 9 × 10⁵ A/m, t_F = 0.8 nm gives roughly 4.75–5.85 mT **for that model's inputs only**. This is a scale comparator, not measured torque for our model. The 1 T drive used to make boundary loss visible on a 60 ps simulation is far stronger; it is not a proposal for device operation. The 20 mT transport-only control is also not a match to their material, field, or pulse duration. A realistic prediction needs a characterized stack, measured torque efficiency and current partition, realistic pulse rise time, and thermal effects. [Sandhoefner et al.](https://doi.org/10.1103/PhysRevB.104.064417) studied boundary-enabled *creation* in engineered interface geometries, not this exact erasure protocol.

## Numerical checks and reproduction

The C++ RHS matches the independent NumPy field-and-Gilbert expression within 1.1 × 10⁻¹⁴ ps⁻¹ for random spins with signed torque under both boundaries. Torque-only alignment with analytic tanh(γ B_DL t) passes to machine precision. On the small test lattices, damping decreases the unforced energy, whereas the zero-damping energy stays within 5.1 × 10⁻⁷ meV over 0.2 ps at 1 fs. The no-drive relaxed controls move by less than 10⁻⁶ nm across 80 ps. The 1 T outcome and charge traces agree at 4, 2 and 1 fs. In addition, the analytic flux fixture checks escape through either edge. Full spins, when requested with `--snapshot`, are plain NumPy arrays separate from compact web assets.

Run from the repository root with the pinned Spirit dependency, NumPy and a C++17 compiler. Rendering additionally needs Pillow and ffmpeg.

```sh
export PYTHONPATH=.
export OPENBLAS_NUM_THREADS=1
r=research/skyrmion-dynamics
mkdir -p /tmp/spin-e4 /tmp/spin-e4-low
python "$r/current_checks.py"
python "$r/current_gate.py" /tmp/spin-e4-audit.json --audit
for b in open periodic; do
  opts=""
  if [ "$b" = periodic ]; then opts=--periodic; fi
  for spec in '0 .004 4' '.25 .002 2' '.25 .004 4' '1 .004 4' '1 .002 2' '1 .001 1' '2 .004 4' '2 .002 2'; do
    set -- $spec
    out="/tmp/spin-e4/${b}_${1}_${3}"
    if [ "$1" = 1 ] && [ "$3" = 1 ]; then
      python "$r/current_gate.py" "$out.json" $opts --dl "$1" --dt "$2" --snapshot "$out.npz"
    else
      python "$r/current_gate.py" "$out.json" $opts --dl "$1" --dt "$2"
    fi
  done
  python "$r/current_gate.py" "/tmp/spin-e4-low/${b}_0.02_4.json" $opts --dl .02 --pulse 120
done
python "$r/current_export.py" /tmp/spin-e4 /tmp/spin-e4-audit.json /tmp/spin-e4-study.json --low /tmp/spin-e4-low
python "$r/current_render.py" /tmp/spin-e4/open_1_1.json /tmp/spin-e4/periodic_1_1.json /tmp/current-pulse.mp4
```

See [observed results and compact traces](results/current-pulse-study.json). For a full material study, compare positive/negative drive and edge offsets, sweep width, torque, pulse shape and duration, and characterize the calibrated heat and torque response before proposing a device threshold.
