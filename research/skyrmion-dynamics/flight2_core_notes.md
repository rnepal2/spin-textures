# Where the winding went: a spatial audit of the warm strip

The outcome atlas uses a 36 ps field/torque pulse and 80 ps recovery on a 48 × 48 triangular monolayer. At 30–40 K, the total charge in an open strip can fluctuate enough that the late-time threshold does not identify the fate of the original texture. This audit inspects actual saved spin configurations, not movie pixels or reconstructed magnetization. These are **targeted matched replays**, not survival probabilities or a claim about experimental temperatures.

## Three independent observables

1. **Structure**: connect sites with negative out-of-plane magnetization through nearest neighbors, respecting periodic axes. Report the largest patch and the next-largest size, patch center, and contact with an open edge. The largest patch is a shape/localization cue, **not track identity**: at 40 K a large edge patch can overtake the original core in this ranking.
2. **Local charge**: sum signed geometric triangle charges whose centroids lie within 1.0, 1.5, and 2.0 nm of the largest patch or of the original core position. Report both, keeping them distinct. A fixed disk is useful for an early on-site collapse but not as a survival test for a moving core. These open-disk charges need not be integers and their exact magnitudes depend on radius.
3. **Where charge was lost**: for each spatial triangle, close the two consecutive snapshots with three oriented side walls in space–time. Each closed prism's solid angles sum to an integer degree (away from ambiguous branch configurations). Shared side contributions cancel by using a common diagonal for both incident prisms. What survives on the physical boundary is the outward charge; the signed prism sum plus boundary term closes the interval's charge balance. Repeat with the other consistent side diagonal. Integer side-wall ambiguity can redistribute an event within a few neighboring triangles or conflate it with edge flow; cross-diagonal, time-cadence and integration-step agreement are more valuable than a precise location. A local positive degree, disappearance of a collocated negative-winding structure, and lack of contact with the edge together support an interior route. A noisy global change, or even a genuine local crossing in a hot no-core background, cannot by itself establish the identity of a destroyed texture.

## Findings

- **Known controls**: analytic static/negative, smooth boundary-translation, and central-shrink cases give, respectively, zero events, outward charge −1 with zero internal events, and one positive interior prism with zero outward charge. The full dynamic 4 T / 1 T-equivalent / 0 K edge replay obtains the same escape balance; the 8 T / zero-torque / 0 K replay has a single central +1 charge change and zero net outward charge.
- **A resolved 40 K interior case**: open 6 T / 0.3 T-equivalent torque, seed 870111. With frames saved every 0.2 ps, both 1 and 2 fs calculations place a +1 prism during **3.2–3.4 ps**, ~**5.34–5.50 nm** from an edge under either side triangulation. The initial-core 1.5 nm disk drops from **−1.05 to −0.02**, while the edge exchanges about −0.10 charge in that interval, not an escape quantity of order −1. This is an interior event in this trajectory despite an unresolved strip-wide terminal label. In the open 8 T / zero-torque / 40 K history, the same spatial diagnostic finds a central +1 at **1.4–1.6 ps** and **5.50 nm from the edge** under both side diagonals and at both 1 and 2 fs. The 1.5 nm disk jumps from −1.06 to −0.03 and the outward increment is +0.07, separate from a much later ambiguous edge crossing in the coarse archive.
- **Second-seed sensitivity (8 ps, 2 fs)**: independent matched seed 870112 also gives central +1 in both selected warm cells. The 6 T / 0.3 T-equivalent event is **7.6–7.8 ps**, 5.50 nm from the edge (local Q −0.91→+0.10; outward +0.04). The 8 T / zero-torque event is **1.4–1.6 ps**, 5.34 nm from the edge (local Q −0.95→+0.01; outward −0.019). Both temporal triangulations agree on the sense and interior location. These are two repeat probes of mechanism, not event probabilities.
- **Matched periodic replays**: with no physical edge, the seeded 40 K, 6 T / 0.3 T-equivalent replay has a central +1 degree at **3.4–3.6 ps** (net sum agrees under both triangulations). The 8 T / zero-torque replay again changes at **1.4–1.6 ps**. Both 30 and 40 K periodic no-seed 6 T / 0.3 T-equivalent controls stay at global Q = 0 to roundoff throughout 116 ps, unlike the matched open controls. These comparisons alter boundary and initial relaxation consistently, not the same microscopic state.
- **Boundary clutter**: in the open 4 T / 1 T-equivalent / 40 K seeded replay the total Q drops as low as −3.33 while large, negatively wound patches continue near the center during recovery. Prism jumps disagree between the two temporal triangulations and are confined to the open-edge neighborhoods. Do not assign one retained or escaped identity just from the largest patch. Even the matched **no-core** open 6 T / 0.3 / 40 K control reaches Q = −0.87, with only a near-edge jump on one side triangulation. At open 30 K in the corresponding background control, whole-strip Q reaches −0.70 without any nonzero prism.
- **Hot periodic null cross-check**: at 6 T / 60 K and without an initial skyrmion, a periodic warm ferromagnetic baseline visits global Q = −2 and −1 before returning to zero. Local, opposite-sign prism events support transient windings in that model history. Removing the edge restores near-integer Q but does **not** make the integer a texture label. The cross-check is under a constant-field bath/seed protocol distinct from the open-strip pulses.

Do not generalize from two selected warm cells to the entire 40 K outcome panel; most high-temperature cells lack sufficient saved frames and/or repeated trajectory checks for route labels. The films/figures should label whether a simulation shows a retained winding, an observed route, or simply a noisy background at its stated field, bath, duration and geometry. “Current” here is damping-like torque-equivalent amplitude, not amperes or an estimate of Joule heating.

## Reproduction and diagnostics

Run at the repository root with Spirit installed (the pulse engine uses the build hash in the saved atlas protocol):

```sh
export PYTHONPATH=".:research/skyrmion-dynamics:../spirit-gate-deps"
export OPENBLAS_NUM_THREADS=1
D=research/skyrmion-dynamics
python "$D/flight2_core_test.py"
# Assuming the stability-atlas-pilot, stability-atlas-30k, and
# stability-atlas-controls raw directories are under ..:
python "$D/flight2_core_nulls.py" ../flight2-core ..
python "$D/flight2_core_replay.py" ../flight2-core/onsets ..
# Optional independent second seed, on two 8 ps early windows:
python "$D/flight2_core_replay.py" ../flight2-core/onsets-seed2 .. --seed2
python "$D/flight2_core_audit.py" ../flight2-core \
  ../stability-atlas-{pilot,30k,controls}/*.npz \
  ../flight2-core/null-*.npz ../flight2-core/onsets/*.npz
python "$D/flight2_core_export.py" /tmp/core-audit.json ../flight2-core/*audit-1.json
python "$D/flight2_core_plot.py" ../flight2-core /tmp/core-audit.png --theme dark
```

The compact records include localized geometry and before/after charge for each nonzero prism, final boundary closure under both triangulations, source hashes and diagnostic bounds. The full time traces are separate from the compact records.
