# Reference physical model

Use classical unit spins on a triangular monolayer. The primitive vectors are a(1, 0) and a(1/2, √3/2). In array order [j, i, xyz], forward bonds go to (i+1,j), (i,j+1), and (i−1,j+1). Each bond is counted once. The DMI vector for an oriented bond points along **ẑ × r̂ᵢⱼ**, with **r̂ᵢⱼ** pointing from i to j.

$$
H=-\sum_{\langle i,j\rangle}
\left[J\mathbf s_i\cdot\mathbf s_j+
\mathbf D_{ij}\cdot(\mathbf s_i\times\mathbf s_j)\right]
-K\sum_i(s_i^z)^2-\mu_s B_z\sum_i s_i^z.
$$

| Quantity | Reference value | Provenance |
| --- | --- | --- |
| J | 7.1 meV/bond | [Hagemeister et al.](https://www.nature.com/articles/ncomms9455) fitted 7.1 ± 0.2 meV |
| D | 0.32 J | Same effective nearest-neighbor model |
| K | 0.07 J per spin | Same model, perpendicular easy axis |
| μₛ | 3 μB | Reference conversion assumption to verify against the chosen stack before production |
| a | 0.272 nm | Reference geometry assumption to verify before production |
| α | 0.1 | Proposed deterministic damping, subject to sensitivity checks |

The paper used Monte Carlo and calibrated its effective exchange through lifetimes. Its update count cannot serve as a physical clock for LLG. This nearest-neighbor baseline is Pd/Fe/Ir-inspired. Exchange frustration and higher-order interactions affect the collapse barrier and lifetime. See [von Malottki et al.](https://www.nature.com/articles/s41598-017-12525-x) and [Impact of higher-order exchange](https://www.nature.com/articles/s41524-026-02034-9).

Energies are in meV, fields in tesla, time in ps, distance in nm, and temperature in K. Use μB = 0.0578838 meV/T, kB = 0.0861733 meV/K and an absolute gyromagnetic ratio of approximately 0.176086 rad/(ps T) for g ≈ 2. With the assumed moment, 4 T gives μₛB ≈ 0.695 meV per aligned spin.

## Effective field and future dynamics

The reference evaluator returns the unconstrained Cartesian gradient of H. The effective field is −∇H/μₛ in tesla. Use γ > 0 and the Gilbert form

$$
\dot{\mathbf s} = \mathbf F+\alpha\mathbf s\times\dot{\mathbf s},
\qquad
\mathbf F=-\gamma\mathbf s\times(\mathbf B_{\mathrm{eff}}+\mathbf B_{\mathrm{th}})
+\gamma B_{\mathrm{DL}}\mathbf s\times(\mathbf p\times\mathbf s).
$$

For tangent F, the explicit derivative is (F + α s × F)/(1 + α²). The Gilbert inversion acts on both torque and precession. A per-component thermal field sampled over Δt has variance 2αkB T/(γμₛΔt) in T². Use the Stratonovich convention with a shared noise draw across predictor and corrector if using stochastic Heun. These are specifications for engine comparison.

## Topology and validation

Order elementary triangles counterclockwise in physical x,y. Periodic runs include wrapped cells and open runs omit triangles beyond the domain. Missing DMI bonds can exert an edge torque on a uniform open configuration. In the atlas convention a down-core, up-background texture of vorticity +1 has Q ≈ −1. Use the [Berg–Lüscher](https://doi.org/10.1016/0550-3213(81)90568-X) charge and track the solid-angle branch cut (triple product near zero with negative denominator) and undefined near-antipodal cases. The reference Q function assumes nonexceptional triangles. Production classification needs snapshots bracketing the event and an independent density integral in physical coordinates.

An open boundary can carry charge out of the domain. An interior lattice event can change charge through configurations for which the continuous interpolation ceases to be well defined. Geometry alone gives neither a barrier nor a rate. See [Bessarab et al.](https://www.nature.com/articles/s41598-018-21623-3) and [Muckel et al.](https://www.nature.com/articles/s41567-020-01101-2).

Install the optional research dependency with pip install -e '.[research]' and run python -m unittest discover -s tests. The atomistic checks cover uniform energies, an isolated DMI bond, the full analytic gradient with open and periodic boundaries, and the sign and periodic translation invariance of a sampled skyrmion.
