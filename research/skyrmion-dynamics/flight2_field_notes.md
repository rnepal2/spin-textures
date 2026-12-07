# Zero-temperature bulk field pulses: the switching map

This map asks which **rectangular perpendicular field pulses** can annihilate a particular relaxed skyrmion within a specified observation window. It is not an equilibrium phase diagram, a spinodal estimate, a stochastic switching-probability map, or a calibration for laboratory equipment.

## Model and protocol

- [Pd/Fe/Ir-inspired triangular reference Hamiltonian](PHYSICAL_MODEL.md) with nearest-neighbor exchange J = 7.1 meV, D/J = 0.32, K/J = 0.07, magnetic moment 3 μB per site, spacing 0.272 nm and Gilbert damping 0.1.
- Doubly periodic atomistic film, temperature 0 K, no spin torque and no open edge. All waveforms at each size use the same skyrmion, relaxed at 4 T with pinned Spirit revision e82250d3b1441, with charge Q = −1 and tangent-gradient residual below 2 × 10⁻⁶ meV. Change the perpendicular field instantaneously to a listed peak, hold for the listed width, return instantaneously to 4 T, and observe a further 10 ps (20 and 40 ps in controls).
- RK4, 2 fs primary integration and synchronized pulse edges; global signed solid-angle charge every 0.1 ps and exactly at the end of the pulse and recovery. A retained endpoint has Q = −1. A loss endpoint has Q = 0 and minimum m_z > 0.99. Neither criterion: unresolved. Charge-change brackets describe stored frames; no interpolation. Periodic geometry rules out escape through an edge, which is a different experiment.
- The coarse map tests 13 peak fields and 13 widths. Adaptive refinement searches **every observed adjacent unlike pair**, not an assumed single threshold. Resolve selected amplitude cuts independently. An apparently uniform interval means only that its **sampled** points agreed; a narrower pocket can lie between samples, and observations end at the stated duration.
- Recheck selected endpoints at 1 and 0.5 fs, on larger periodic lattices, and for longer recovery. Native Spirit SIB comparisons independently integrate selected protocols and inspect the signed-solid-angle branch crossings on their stored states.
- Compare with the separate [quasistatic continuation bracket](FIELD_GATE.md), 8.43750–8.46875 T, as a reference, not a replacement for the pulse data. The quasistatic protocol prepares a different near-local-minimum state at each field; a sudden step from the 4 T texture does not. Peak field, field history and recovery window all matter.

## Tested boundaries

The table gives neighboring sampled outcomes, not an interpolated universal switching threshold.

| Fixed input | Retained | Lost |
| --- | ---: | ---: |
| 6.50 T peak | 2.59 ps | 2.62 ps |
| 7.00 T peak | 1.66 ps | 1.69 ps |
| 8.00 T peak | 1.12 ps | 1.16 ps |
| 10.00 T peak | 0.69 ps | 0.72 ps |
| 0.75 ps pulse | 9.641 T | 9.657 T |
| 1.25 ps pulse | 7.688 T | 7.704 T |
| 4, 8, or 16 ps pulse | 6.438 T | 6.454 T |

The 6.50 T duration pair agrees on 48², 64² and 96² lattices, at timesteps down to 0.5 fs and with 20 ps recovery. At 2.62 ps duration, global Q drops at 3.20–3.30 ps, after the pulse. Independent Spirit SIB at 64² and 1 fs reproduced the 4 ps peak-field pair: at 6.438 T Q remained −1, and at 6.454 T one core triangle crossed the branch cut at 3.35–3.40 ps while the pulse was still on. A sudden step from 4 T can therefore produce loss substantially below the quasistatic continuation interval. Conversely, even 10 T preserves winding when limited to 0.5 ps in this map. Neither observation alone locates an equilibrium stability boundary.

At identical 6.50 T peak **and four full picoseconds at that peak**, a 0.5 ps linear rise loses winding and a 1.0 ps rise retains it, at both tested lattice/timestep settings (48²/2 fs and 64²/1 fs). The longer ramp actually adds more excess field-time area (11.25 versus 10.625 T·ps), so neither a smaller peak, shorter peak dwell, nor smaller pulse area explains retention. This comparison is for the specified histories only.

## What to compare

A fixed rectangular pulse occupies a single point in the peak-field × duration map. In the matched-area control, **7.0 T × 1.5 ps retained** winding while **8.5 T × 1.0 ps** and **10.0 T × 0.75 ps** lost it. All three had 4.5 T·ps of excess field-time area above 4 T. Area is not work: for the Zeeman term, the net field work across the two idealized field changes is the moment per site times the excess peak field times the change in the sum of all out-of-plane spin components between pulse onset and return. The intervening constant-field LLG evolution dissipates energy rather than contributing field work. The three net field works were 48.2, 61.6 and 70.4 meV, respectively; those numbers are not zero-field barriers or estimates of experimental energy deposition.

Neither the largest field nor the integrated field guarantees erasure. The state at the instant of return is part of the protocol. Peak intensity, duration and preparation are control parameters; Q, core contrast and relaxation are observables, not additional forcings.

## Matched replay

At a common 1.25 ps pulse length, **7.50 T retained** the skyrmion and **7.75 T lost** it in a 64 × 64, 1 fs verification at 12 ps recovery. Both peaks are below the separate quasistatic bracket. The loss did not occur while the larger pulse was still on. At 2.275–2.300 ps (1.025–1.050 ps after return to 4 T), the triangle at row/column vertices (32,32), (32,33) and (33,32) was the only sampled branch crossing: its signed triple product changed from −0.07410 to +0.20836 while both solid-angle denominators were negative. The final minimum `m_z` was 0.9999905. This supports interior loss in this model, not a measured collapse field. The independent native Spirit SIB integrator reproduces both endpoint labels and localizes the same triangle in its separately sampled 2.25–2.30 ps bracket.

The replay uses saved spin states only, with timing labels in elapsed simulation time, synchronized applied field and global `Q`, and a full-lattice inset. Its close-up uses physical coordinates. Playback is slowed near the event; it is not a real-time movie. The pulse diagrams are prescribed inputs.

## Numerical audit

The [archived matrix](results/flight2-field-bulk-map.json) contains 474 abrupt-pulse runs: 169 coarse tests, 201 additional primary refinement tests, and 104 controls. Of 370 primary tests, 164 retained winding and 206 lost it; 65 of the 206 losses occurred only after the return to 4 T. These are counts of deliberately sampled protocols, not probabilities. All 19 opposite-outcome duration brackets span at most 0.04 ps; no reverse crossing appeared at the sampled widths. All 104 selected controls matched their primary classification across the tested changes in lattice size, timestep or recovery window. Recovery-only checks held the primary numerics fixed and extended the post-pulse observation to 40 ps. The largest preprojection norm error was 6.5e-09; no rise in fixed-field energy was detected at the saved times.

The wide-field scan reuses the [audited stage-exact waveform RK4 kernel](flight_field_kernel.cpp). Separate compact records contain the [lower-peak native SIB check](results/flight2-field-native-low-peak.json), [replay native SIB check](results/flight2-field-spirit-check.json), [replayed RK4 geometry](results/flight2-field-replay-check.json), [equal-area work](results/flight2-field-equal-area.json), and [16 rise-history comparisons](results/flight2-field-same-peak-dwell.json).

## Reproduce

From the repository root with the pinned Spirit installation, C++17 compiler, plotting dependencies and FFmpeg:

```sh
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH=".:../spirit-gate-deps"
d=research/skyrmion-dynamics
o=/tmp/bulk-pulse-map
mkdir -p "$o"
python "$d/flight2_field_tests.py"
for mode in grid refine amplitude converge focus recovery; do
  python "$d/flight2_field_map.py" "$o/bulk-checkpoint.jsonl" --mode "$mode" --workers 2
done
python "$d/flight2_field_export.py" "$o/bulk-checkpoint.jsonl" "$o/pulse-map.json" --csv "$o/pulse-map.csv"
for theme in dark light; do
  python "$d/flight2_field_plot.py" "$o/pulse-map.json" "$o/pulse-map-$theme.svg" --theme "$theme"
done
python "$d/flight2_field_history.py" "$o/same-peak-dwell.jsonl"
python "$d/flight2_field_capture.py" "$o/replay" 7.50 1.25 7.75 1.25 --size 64 --dt-fs 1
python "$d/flight2_field_replay.py" "$o/replay/snapshot-1.npz" "$o/replay/snapshot-2.npz" "$o/replay.mp4"
python "$d/flight2_field_spirit_check.py" "$o/spirit-compare.json" 7.50 1.25 7.75 1.25 --size 64 --dt-fs 1
python "$d/flight2_field_spirit_check.py" "$o/spirit-low-peak.json" 6.438 4.0 6.454 4.0 --size 64 --dt-fs 1
python "$d/flight2_field_capture.py" "$o/impulse" 7.00 1.50 8.50 1.00 10.00 0.75 --size 48 --dt-fs 1
python "$d/flight2_field_impulse.py" "$o/equal-area.svg" "$o/impulse"/snapshot-{1,2,3}.npz
```

Run modes sequentially because the checkpoint is append-only. Equal protocol keys are skipped on restart. Do not point two writers at the same checkpoint.
