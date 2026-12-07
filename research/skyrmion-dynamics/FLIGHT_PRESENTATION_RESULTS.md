# What topological protection protects: presentation evidence

This packet asks what happens to a single, relaxed skyrmion when field, heat, a temperature gradient, or a spin torque is varied. “Protection” means conservation of degree for a smooth unit-spin field under appropriate boundary conditions. Physical resilience in these calculations depends on the excitation, the available boundary, and the stated observation time. None of the numeric inputs below is a device specification.

| Experiment | Finding supported by the reference model | How the comparison was checked |
| --- | --- | --- |
| Route energetics | At 4 T on the 48 × 72 strip, edge escape costs 31.0 meV and interior collapse costs 37.7 meV. Their ordering reverses between 4.550 and 4.575 T. | Same initial skyrmion and relaxed edge background, index-one saddles and downhill checks, two strip widths. [Barrier and field sweep](SADDLE_SWEEP.md). |
| Perpendicular field | At a fixed 8 T peak, the 4.4 ps rise loses winding and the 4.5 ps rise retains it in the 48² test. A separate short pulse can lose Q after returning to 4 T. | Vary rise and width independently, hold the peak dwell fixed in a separate control, repeat timestep and size checks, include recovery. [Waveform study](flight_field_report.md). |
| Uniform temperature | In 48² runs, 4 T gave 0/24 losses at both 20 and 40 K. At 7 T the counts were 14/24 at 20 K and 22/24 at 40 K. The ascertainable onset window was 18 ps. | 129 trajectories including controls. Exact binomial intervals, persistent Q-loss and right-censoring. The small 64² cohort does not establish size invariance. [Thermal ensemble](flight_heat_report.md). |
| Temperature gradient | A local imposed bath gradient produces hotward center drift with winding retained under the tested protocol. At initial slopes 1.11 to 8.89 K/nm, the paired drift spans 0.141 to 1.055 nm over 32 ps. The same-slope size check supports the direction but changes the magnitude. | Matched reversed gradients and uniform baths, common noise, paired trajectories, difference of signed responses, timestep and geometry checks. [Temperature-gradient study](flight_gradient_notes.md). |
| Spin torque | At +5 mT field-equivalent drive the periodic mean motion makes an 82.6° angle to the strip axis. Weak open motion approaches this angle as the strip widens. A stronger 36 ps pulse in the open case can cause escape during recovery. | Same fixed 4 T reference bias, reversed weak drive and duration/width controls, separate 2 and 4 fs delayed-escape checks and signed open-edge flux. [Torque study](flight_torque.md). |
| Local anisotropy | At 4 T, a synthetic soft patch raises the tested centered interior barrier from 37.69 to 46.96 meV without changing Q in the relaxed skyrmion. | Four patch strengths in 48² and 64², constrained Hessians, independent curvature and opposite downhill basin checks. [Defect study](flight_defect_notes.md). |
| Equilibrium reproduction | Free cell shear leaves the published mixed-DMI square preference unreproduced at the tested point: a weakly perturbed square seed relaxes to the lower-energy three-wave state. | Strict primitive-cell results, symmetry-preserving and perturbed starts, and separately marked doubled-cell runs that failed a residual gate. [Affine-cell benchmark](flight_phase_report.md). |

## How to present the figures and films

1. Start with geometry: winding remains invariant under a smooth deformation with a fixed uniform boundary. The open edge and the atomic triangle evade different assumptions.
2. Show the 4 T barrier comparison and the field-dependent ordering. The path coordinate measures distance in configuration space. An energy barrier does not alone determine a lifetime.
3. Play the two matched field waveforms. The embedded clock gives model time. The 4K atomic crop is a separate narrower view of one abrupt step, not the source of the ramp bracket.
4. Show the thermal ensemble alongside the separate temperature-gradient transport panel. The uniform-temperature movie is a single prior 20 K realization at 4/8 T; it illustrates a path, not the ensemble statistics at 4/7 T. The gradient replays show measured centers, not invented spin states.
5. Show weak torque trajectories and the strong-pulse recovery evidence. The torque movie shows the previously verified 60 ps boundary comparison, not the newly tested 36 ps delayed case.
6. Use the defect and phase comparisons as extensions. The defect saddle is one centered route, not an optimum over all paths. Equilibrium energy ordering is a separate continuum calculation in the paper’s normalized units.

## Model and limits

The atomistic comparisons use a classical nearest-neighbor triangular monolayer with exchange 7.1 meV, interfacial DMI 2.272 meV, anisotropy 0.497 meV, moment 3 μB per site, and spacing 0.272 nm. The damping used in the shown dynamics is 0.1. See [Hamiltonian and units](PHYSICAL_MODEL.md) and [matched implementation checks](FIELD_GATE.md). Uniform heat and gradient are prescribed local stochastic baths. Spin torque amplitudes are field-equivalent inputs, not applied magnetic fields or electrical current densities.

Before predicting an experiment, select a stack, establish its material parameters, calibrate the delivered waveform, heat profile, and torque, and verify both lateral geometry and observation window. The program does not determine material lifetimes, a universal switching threshold, or the full equilibrium phase diagrams. [Visual style](VISUAL_STYLE.md) governs signs, colors, labels and dark/light output.
