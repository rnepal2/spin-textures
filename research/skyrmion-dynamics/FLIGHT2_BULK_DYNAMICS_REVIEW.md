# What does topology protect? Bulk stability and current dynamics

The reference system is a classical nearest-neighbor triangular monolayer
parameterized for fcc-Pd/Fe/Ir(111). These results are calculated for a
specified initial state, drive, boundary, damping and time window. They
are not an equilibrium phase diagram, a measured lifetime, or a material
switching specification.

## Stability: perpendicular field without an edge

For 370 primary zero-temperature pulse cases, 164 retained winding and
206 unwound; 65 of the observed losses occurred after return to the
4 T bias. These counts describe the sampled design, not probabilities.
All 104 additional numerical/size/recovery controls reproduced the matched
outcome. The 6.50 T duration contrast (2.59 ps retains, 2.62 ps unwinds)
held on the tested 48², 64² and 96² systems and at the tested timesteps.
Increasing a 6.50 T rise from 0.5 to 1 ps changed loss to retention at
the same peak dwell; a quasistatic control still retained near 8.44 T.
Independent native Spirit checks agreed on a representative during-pulse
and after-pulse transition. See [the field study](flight2_field_notes.md).
For the review figure, a continuous guide is confined to 16 ascending peak
fields between 6.50 and 8.50 T with adjacent opposite outcomes. The drawn
band is interpolation between tested brackets, not a statistical confidence
interval or evidence about unsampled gaps.

## Stability: temperature and a stated observation window

The periodic stochastic tests relax a separate skyrmion at each *constant*
field before enabling the bath; they do not repeat the zero-temperature
4 T pulse protocol. The onset must stay below the net winding magnitude
threshold across measured samples spanning 2 ps. The 6/12/18 ps views
show timing from the same trajectories, and map uncertainty is retained.
At 60 K, no-skyrmion controls can develop integer winding, so this row
describes **net winding**, not the identity or lifetime of the seeded core.
In the 840 primary trajectories (24 per field/temperature cell), the
7 T loss counts by 18 ps were 1, 11, 20 and 24 of 24 at 10, 20, 30 and
40 K. At 7.5 T/10 K, the same cohort goes from 1/24 by 6 ps to 5/24
by 12 ps and 10/24 by 18 ps. At 4 T the 0/24 per-condition observations
do not establish a zero probability; the pointwise exact upper bound
is 14.25%. See [thermal ensemble and audit](flight2_heat_report.md).

## Dynamics: torque, translation, and escape

Signed weak periodic torque gives nearly linear speed, with drift about
83° from the strip axis over the tested early fitting window. Open-strip
width changes deflection and escape timing. At ±0.5 T-equivalent, the
narrow open strip reached its recovered background 35 ps after switch-off;
the wider strip retained winding under the same pulse and recovery.
Even +3 T-equivalent for 120 ps transported and deformed the periodic
skyrmion without unwinding it under this protocol. This cannot be
generalized to arbitrary currents, pulses or stacks, and the amplitude
is not a directly calibrated electrical current density.
See [torque study](flight2_torque.md).

## Route check: original core versus global charge

Selected 40 K simulations find an interior winding change more than
5 nm from the edge. Both tested temporal triangulations, timestep
refinement, independent seeds and periodic replays support the selected
route, rather than inferring it merely from the sign of global Q.
Hot matched uniform starts and open-boundary backgrounds show why the
aggregate diagnostic alone does not establish lineage. See
[local audit and null controls](flight2_core_notes.md).

## Reproduction and limits

The code uses the checked reference Hamiltonian and Spirit version in
[model and units](PHYSICAL_MODEL.md). Trajectory-level JSON, CSV,
graphics, and selected replays accompany the review archive. Larger
spin snapshots are reproducible with the per-study entrypoints.
Source literature for context: [experimental collapse mechanisms](https://doi.org/10.1038/s41567-020-01101-2),
[exchange frustration](https://doi.org/10.1038/s41598-017-03391-8), and
[2026 higher-order exchange and lifetime comparisons](https://doi.org/10.1038/s41524-026-02034-9).
No barrier or finite-time frequency here is a device lifetime or a
prediction for different material parameters.
