"""Numerical topological charge calculators."""

from __future__ import annotations

import math
from dataclasses import dataclass

from .models import Spin


@dataclass(frozen=True)
class TopologyResult:
    finite_difference_q: float
    solid_angle_q: float
    density: list[list[float]]
    boundary_coherence: float
    max_neighbor_angle: float


def dot(a: Spin, b: Spin) -> float:
    return a.nx * b.nx + a.ny * b.ny + a.nz * b.nz


def cross(a: Spin, b: Spin) -> Spin:
    return Spin(
        a.ny * b.nz - a.nz * b.ny,
        a.nz * b.nx - a.nx * b.nz,
        a.nx * b.ny - a.ny * b.nx,
    )


def sub(a: Spin, b: Spin) -> Spin:
    return Spin(a.nx - b.nx, a.ny - b.ny, a.nz - b.nz)


def mul(a: Spin, scalar: float) -> Spin:
    return Spin(a.nx * scalar, a.ny * scalar, a.nz * scalar)


def triangle_solid_angle(a: Spin, b: Spin, c: Spin) -> float:
    numerator = dot(a, cross(b, c))
    denominator = 1.0 + dot(a, b) + dot(b, c) + dot(c, a)
    return 2.0 * math.atan2(numerator, denominator)


def compute_density(grid: list[list[Spin]], extent: float) -> tuple[list[list[float]], float]:
    size = len(grid)
    spacing = (2.0 * extent) / (size - 1)
    density = [[0.0 for _ in range(size)] for _ in range(size)]
    total = 0.0
    for j in range(1, size - 1):
        for i in range(1, size - 1):
            dx = mul(sub(grid[j][i + 1], grid[j][i - 1]), 1.0 / (2.0 * spacing))
            dy = mul(sub(grid[j + 1][i], grid[j - 1][i]), 1.0 / (2.0 * spacing))
            value = dot(grid[j][i], cross(dx, dy)) / (4.0 * math.pi)
            density[j][i] = value
            total += value * spacing * spacing
    return density, total


def compute_solid_angle_q(grid: list[list[Spin]]) -> float:
    size = len(grid)
    total = 0.0
    for j in range(size - 1):
        for i in range(size - 1):
            a = grid[j][i]
            b = grid[j][i + 1]
            c = grid[j + 1][i + 1]
            d = grid[j + 1][i]
            total += triangle_solid_angle(a, b, c)
            total += triangle_solid_angle(a, c, d)
    return total / (4.0 * math.pi)


def boundary_coherence(grid: list[list[Spin]]) -> float:
    size = len(grid)
    edge: list[Spin] = []
    for i in range(size):
        edge.append(grid[0][i])
        edge.append(grid[size - 1][i])
    for j in range(1, size - 1):
        edge.append(grid[j][0])
        edge.append(grid[j][size - 1])

    mean = Spin(
        sum(s.nx for s in edge) / len(edge),
        sum(s.ny for s in edge) / len(edge),
        sum(s.nz for s in edge) / len(edge),
    )
    spread = sum(math.acos(max(-1.0, min(1.0, dot(s, mean)))) for s in edge) / len(edge)
    return max(0.0, 1.0 - spread / math.pi)


def max_neighbor_angle(grid: list[list[Spin]]) -> float:
    size = len(grid)
    max_angle = 0.0
    for j in range(size):
        for i in range(size):
            if i + 1 < size:
                max_angle = max(max_angle, math.acos(max(-1.0, min(1.0, dot(grid[j][i], grid[j][i + 1])))))
            if j + 1 < size:
                max_angle = max(max_angle, math.acos(max(-1.0, min(1.0, dot(grid[j][i], grid[j + 1][i])))))
    return max_angle


def compute_topology(grid: list[list[Spin]], *, extent: float = 1.35) -> TopologyResult:
    density, finite_difference_q = compute_density(grid, extent)
    return TopologyResult(
        finite_difference_q=finite_difference_q,
        solid_angle_q=compute_solid_angle_q(grid),
        density=density,
        boundary_coherence=boundary_coherence(grid),
        max_neighbor_angle=max_neighbor_angle(grid),
    )

