# What does topological protection mean in a magnet, and how strong is it?

*Meromorphy working draft. This is a reference-model investigation, not a materials prediction or a report of new laboratory measurements. Figure and film notes are for editing, not narrative.*

Start with a skyrmion, a tiny swirl of magnetization. Stretch it into an ellipse. Push the center sideways. Twist the spins gently. The swirl has changed its shape, but, with its boundary held fixed, it still wraps the sphere of possible spin directions once. The winding number, **Q**, has not changed.

Now set two copies in the same magnetic strip. In one calculation, the swirl contracts until a triangle of neighboring spins stops defining an unambiguous patch of the sphere. In the other, the swirl goes out the side of the strip. Both end with no skyrmion. In the second case, nothing in the interior needs to tear. The winding simply leaves the part of the magnet we are counting.

## The guarantee, and what goes unstated

A continuous field of unit-length spins with a fixed uniform boundary cannot change its integer degree by smooth deformation. Neither the energy nor the time appears in that statement. Real magnets have atomic spacing and often open boundaries. A few sharply varying spins can spoil the smooth interpolation, or the spins at an open edge can rotate and let winding out. Charge conservation tells us which assumptions a pathway must evade. It does not tell us which pathway costs least or how quickly the magnet takes it.

*Visual 1: fixed-boundary stretch next to open-edge crossing. These are prescribed fields, not dynamical trajectories. Label the slider deformation/displacement; show Q and the local density.*

## How much does it cost?

At 4 T, start from the same relaxed skyrmion in the same triangular strip and hold the field and material parameters fixed. The edge-escape path climbed **31.0 meV** before descending to the field-polarized background, compared with **37.7 meV** for interior collapse. The edge path changed Q gradually. For interior collapse, its discrete value jumped by one when one atomic triangle crossed the solid-angle branch cut. Both routes reached the same final state: the interior is field-polarized, but DMI cants the spins at the edge.

The cheaper route can change even within this one model. At **4.550 T** the edge route still had the lower barrier; at **4.575 T** the interior route did. We compared stationary saddles with downhill checks, not peaks along arbitrary hand-drawn deformations. The bracket describes an ordering of *energies* for two resolved routes. The more frequent route at a particular temperature can differ because the thermal rates also depend on fluctuations and the availability of different pathways.

*Visual 2: both 4 T energy/Q profiles with the same energy scale and starting state. Label horizontal position “distance along path,” not time. Inset: one atomic triangle at collapse, open edge at escape. Follow with the two barriers versus field and shade the order-reversal bracket.*

## Three practical ways to put protection to the test

**Change the field.** Compare a slow sequence of relaxations with a sudden field step. At the same 8 T endpoint the relaxed skyrmion survived, but an abrupt pulse from 4 T erased winding. On a larger 96 × 96 periodic lattice, the atomic replay puts the Q jump between 1.670 and 1.675 ps. The difference is the route taken through spin configurations, not a contradiction. The model field couples through the Zeeman energy: with the assumed 3 μB moment, 4 T contributes about 0.695 meV per aligned spin. Neither the 8 T pulse nor the quasistatic instability bracket is a universal switching field.

**Add heat.** Start independent runs from the same configuration, specify temperature and duration, and count both losses and survivors. In the 20 K periodic pilot, no run lost winding at 4 T (0 of 8), while 4 of 8 did at 7 T in the same 18 ps observable onset window. Each run began from the relaxed state at its own field. A run still intact when we stop is right-censored, not immortal. Compare survival over the quoted time window; do not convert a barrier to a lifetime without a rate prefactor. In the reference strip, the edge saddle has a nearly free mode along the boundary, so it should not be treated as an ordinary stiff fluctuation when estimating a rate.

**Heat one side more than the other.** This tests transport rather than uniform-temperature survival. In a separate 4 T periodic run, the same ten noise seeds experienced reversed spatial bath profiles. The temperature profile averaged 25 K and began near a slope of 8.9 K/nm at the core. After 32 ps the drift component that reversed with the gradient was **1.07 nm toward the hotter side**; the transverse component was not resolved, and Q stayed near −1. A steep prescribed bath profile is not a measured heat current or an analysis of which microscopic force dominates. Experiments such as [real-space skyrmion motion under heat flow](https://doi.org/10.1038/s41467-021-25291-2) provide context, not a transferable speed.

**Apply torque.** A spin–orbit torque can move a texture without erasing it. In the matched 60 ps pulse, the open strip lost its skyrmion by escape while the periodic control still had Q = −1 and moved diagonally. At pulse end its displacement was 1.18 nm along and 8.64 nm across the strip (82.2° from the strip axis); at the end of recovery, Q was unchanged. This was a strong, field-equivalent torque input, not a calibrated current density. A separate 20 mT torque control moved the texture a fraction of a nanometre without loss. Compare periodic and open geometries under the same pulse, then remove the drive and ask what remains. Record displacement, deformation and winding separately, and state whether the torque is given as a field-equivalent amplitude or calibrated to a current density. Geometry, spin transport and pulse duration prevent a single universal current threshold.

*Visual 3: show elapsed simulation time and Q on the actual field-pulse movie. Slow the replay around the atomic transition, but do not rescale the time labels. When adding the thermal and torque figures, label the sample size/window and pulse amplitude/time; keep no-loss, unresolved, or right-censored runs visible.*

## Doing it for real

The calculations use the same atomistic reference Hamiltonian except for the controlled local defect. The [continuum equilibrium benchmarks](PHASE_RELAXATION.md) are a separate check of normalized parameters and competing phases. A lower equilibrium free energy does not, on its own, erase a skyrmion that is trapped in a different local minimum.

In a simulation, start with the Hamiltonian, units, bias, initial texture and boundaries. Validate spin length and energy behavior and rerun near the event with a smaller time step. The feature-branch experiment notes include the seed, solver, convergence limits, and primary references for each test. In an experiment, a natural comparison would use the same material stack and perpendicular field, with controlled distance to a patterned edge, controlled temperature, and an independently calibrated drive. Use a suitable imaging technique to distinguish motion from annihilation and repeat the experiment rather than relying on a single switching event. A pinning site can hold a skyrmion in place without making annihilation impossible; location and winding are different outcomes. A synthetic patch with weaker easy-axis anisotropy trapped the core at 4 T without changing Q and shifted the matched field-relaxation outcome by about 0.75 T. We measured local stability and relaxed outcomes, not a defect depinning barrier.

The best summary is not that skyrmions are either protected or unprotected. Winding is a mathematical invariant under stated rules. Robustness is what you measure once you specify a material, the ways winding can change, and how hard or how long you try.

### Grounding sources

- [Nepal dissertation](https://digitalcommons.unl.edu/dissertations/AAI22588295/): stability, dynamics and nucleation.
- [Berg–Lüscher lattice charge](https://doi.org/10.1016/0550-3213(81)90568-X) and [Muckel et al. on observed collapse mechanisms](https://doi.org/10.1038/s41567-020-01101-2).
- [Bessarab et al. on racetrack escape, collapse and rates](https://doi.org/10.1038/s41598-018-21623-3) and [Schrautzer et al. on higher-order exchange and prefactors](https://doi.org/10.1038/s41524-026-02034-9). Those models have distinct parameters and should not be used to calibrate our numeric barriers without a separate benchmark.
- [Woo et al. time-resolved current-driven motion](https://doi.org/10.1038/ncomms15573) and [Sandhoefner, Raeliarijaona, Nepal et al. on pulse-driven boundary nucleation](https://doi.org/10.1103/PhysRevB.104.064417). Nucleation in their model is not a reversal of our escape trajectory.
