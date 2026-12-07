# Stability and Dynamics of Magnetic Skyrmions

This project asks which changes topology forbids, what energy it costs to leave a metastable state, and how long a skyrmion survives under a stated perturbation. The atlas will host the experiments and reproducible data. Meromorphy will carry the scientific narrative.

The existing atlas evaluates analytic fields on open square grids. Its 3D viewer, density map, and two charge estimators support geometric demonstrations. Its energy proxies and analytic controls cannot establish metastability, a collapse field, or a lifetime. Physical runs use a separate triangular-lattice model. The browser will consume exported runs so simulations can be repeated without rebuilding the site.

| Gate | Question | Evidence required |
| --- | --- | --- |
| Foundation | Are units, signs, and bond counting consistent? | Reference Hamiltonian, finite-difference gradient checks, and oriented-triangle charge tests |
| E1 · Geometry | When is charge invariant? | Analytic deformation with fixed boundary and a translated texture crossing an open edge, with both charge estimators |
| E2 · Field stability | Where does the isolated skyrmion lose metastability? | Periodic zero-temperature continuation followed by converged field-pulse trajectories |
| E5 · Energy landscapes | What does each pathway cost? | GNEB paths for bulk collapse and edge escape, with stationary saddles and resolved exceptional triangles |
| E3 · Thermal stability | How does survival depend on field, temperature, and time? | Seeded ensembles, censored survival curves with uncertainty, and comparison to transition-state estimates |
| E4 · Current-driven dynamics | When does a pulse cause transport, deformation, or annihilation? | Matched torque protocols with periodic/open boundaries and post-pulse classification |
| E6 · Confinement and defects | How do edges and defects affect pinning and collapse? | Independent pinning and annihilation measurements with clean controls |

## Thesis and phase diagrams

The site uses the shorter project title above. Cite the dissertation as [Stability, Dynamics, and Nucleation of Magnetic Skyrmions](https://digitalcommons.unl.edu/dissertations/AAI22588295/) (Nepal, 2019).

Keep a separate figure track for [DMI symmetry and equilibrium phase diagrams](https://doi.org/10.1103/PhysRevB.93.064428), [boundary nucleation](https://doi.org/10.1103/PhysRevMaterials.2.124401), and [regular and in-plane textures at DMI interfaces](https://doi.org/10.1103/PhysRevB.104.064417). Begin with the published axes and normalization, then obtain original data/scripts or reproduce the energy comparisons using the paper's Hamiltonian. Record figure number, parameters, and reproduction or reuse status. Equilibrium phase boundaries and isolated-skyrmion metastability thresholds answer different questions and need separate plots.

The initial reproduction targets are Figs. 3, 6 and 9 of [Güngördü et al.](https://arxiv.org/pdf/1510.04262#page=5), spanning pure Rashba/Dresselhaus, mixed Rashba–Dresselhaus, and tilted Rashba cases. Use the published axes AₛJ/D² and HJ/D². Compare the spiral, ferromagnetic, skyrmion lattice, and square-cell candidates after optimizing the cell as in Appendix E. Check energy differences and convergence near crossings before plotting boundaries. The Research page links to the source figures while this work is pending.

## First production run

1. Cross-check the reference model against a pinned [Spirit](https://doi.org/10.1103/PhysRevB.99.224414) build on identical states. Use Spirit for production relaxation, LLG and GNEB after matching geometry, anisotropy sign, DMI bond orientation, and energy normalization. Keep the small NumPy model as an independent reference.
2. Relax a seeded Néel skyrmion near 4 T at zero temperature with periodic boundaries. Check for a converged local minimum and use the uniform state as an energy reference. Continue the relaxed state toward higher field in 0.5 T increments, with 0.05–0.1 T refinement near loss of the branch. Report a bracket and repeat across 64², 128² and 256² sites before reporting an instability field.
3. Run pulses below and above the bracket. Test 2, 1 and 0.5 fs timesteps, verify unit length and energy behavior during undriven relaxation and conservative dynamics, and confirm the event persists under refinement. These step sizes and field increments are trial settings.
4. Export a versioned run manifest with engine revision, config, units, boundary, seed, convergence settings, and checksums. Keep full-precision snapshots separate from compact web assets. Retain energy components, both charge estimators, radius, center, maximum neighbor angle, and exceptional-triangle diagnostics. Refine snapshot cadence near the transition and include atomically resolved frames alongside the whole field. Label physical time, field step, and minimum-energy-path coordinate independently.

Release gates are feature-branch commits. The production Pages workflow deploys from main. Merge after scientific and visual review.

## Latest field result

See [the E2 field-stability report](FIELD_GATE.md) for the completed Spirit Hamiltonian comparison and the zero-temperature continuation bracket at three box sizes, plus converged field-pulse tests. Treat relaxation and finite-time pulses as separate protocols. The [E5 matched-barrier study](BARRIER_GATE.md) compares interior collapse and edge escape from the same relaxed state at 4 T. The next checks are dependence on field and temperature, and calibrated spin-torque simulations.
