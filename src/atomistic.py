"""Reference energies and charge for a triangular magnetic monolayer."""

from dataclasses import dataclass, field
from math import pi, sqrt

import numpy as np
from numpy.typing import NDArray

MU_B_MEV_PER_T = 0.0578838
ROOT3_OVER_2 = sqrt(3) / 2
FORWARD_BONDS = (
    (1, 0, (0.0, 1.0, 0.0)),
    (0, 1, (-ROOT3_OVER_2, 0.5, 0.0)),
    (-1, 1, (-ROOT3_OVER_2, -0.5, 0.0)),
)


@dataclass(frozen=True)
class Material:
    exchange_mev: float = 7.1
    dmi_mev: float = 0.32 * 7.1
    anisotropy_mev: float = 0.07 * 7.1
    moment_bohr: float = 3.0
    spacing_nm: float = 0.272


@dataclass(frozen=True)
class Energy:
    exchange_mev: float
    dmi_mev: float
    anisotropy_mev: float
    zeeman_mev: float

    @property
    def total_mev(self) -> float:
        return self.exchange_mev + self.dmi_mev + self.anisotropy_mev + self.zeeman_mev


def _dot(a: NDArray, b: NDArray) -> NDArray:
    return np.sum(a * b, axis=-1)


@dataclass(frozen=True)
class TriangularLattice:
    nx: int
    ny: int
    periodic: bool | tuple[bool, bool]
    bonds: tuple[tuple[NDArray, NDArray, NDArray], ...] = field(
        init=False, repr=False, compare=False
    )
    triangles: NDArray = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        px, py = (self.periodic, self.periodic) if isinstance(self.periodic, bool) else self.periodic
        if self.nx < (3 if px else 2) or self.ny < (3 if py else 2):
            raise ValueError("Each dimension needs at least two open or three periodic sites.")

        j, i = np.indices((self.ny, self.nx))
        bonds = []
        for di, dj, dmi_axis in FORWARD_BONDS:
            u, v = i + di, j + dj
            valid = (px | ((u >= 0) & (u < self.nx))) & (py | ((v >= 0) & (v < self.ny)))
            start = (j * self.nx + i)[valid]
            end = ((v % self.ny) * self.nx + u % self.nx)[valid]
            bonds.append((start, end, np.array(dmi_axis)))
        object.__setattr__(self, "bonds", tuple(bonds))

        cells = (slice(None) if py else slice(None, -1),
                 slice(None) if px else slice(None, -1))
        i, j = i[cells], j[cells]
        a = j * self.nx + i
        b = j * self.nx + (i + 1) % self.nx
        c = ((j + 1) % self.ny) * self.nx + i
        d = ((j + 1) % self.ny) * self.nx + (i + 1) % self.nx
        triangles = np.stack((np.stack((a, b, c), axis=-1), np.stack((b, d, c), axis=-1)))
        object.__setattr__(self, "triangles", triangles.reshape(-1, 3))

    def _sites(self, spins: NDArray) -> NDArray:
        if spins.shape != (self.ny, self.nx, 3):
            raise ValueError(f"Expected spin array with shape {(self.ny, self.nx, 3)}.")
        return np.asarray(spins, dtype=float).reshape(-1, 3)

    def energy_gradient(
        self, spins: NDArray, material: Material, field_t: float
    ) -> tuple[Energy, NDArray]:
        """Evaluate H and its Cartesian gradient before projecting onto the spin spheres."""
        sites = self._sites(spins)
        gradient = np.zeros_like(sites)
        exchange = dmi = 0.0
        for start, end, axis in self.bonds:
            a, b = sites[start], sites[end]
            d = material.dmi_mev * axis
            exchange -= material.exchange_mev * _dot(a, b).sum()
            dmi -= _dot(np.cross(a, b), d).sum()
            gradient[start] += -material.exchange_mev * b + np.cross(d, b)
            gradient[end] += -material.exchange_mev * a - np.cross(d, a)

        z = sites[:, 2]
        zeeman = material.moment_bohr * MU_B_MEV_PER_T * field_t
        gradient[:, 2] -= 2 * material.anisotropy_mev * z + zeeman
        return Energy(
            float(exchange), float(dmi),
            float(-material.anisotropy_mev * (z @ z)), float(-zeeman * z.sum()),
        ), gradient.reshape(spins.shape)

    def charge(self, spins: NDArray) -> float:
        """Berg–Lüscher charge for unit spins with nonexceptional triangles."""
        a, b, c = self._sites(spins)[self.triangles].transpose(1, 0, 2)
        numerator = _dot(a, np.cross(b, c))
        denominator = 1 + _dot(a, b) + _dot(b, c) + _dot(c, a)
        return float(np.arctan2(numerator, denominator).sum() / (2 * pi))
