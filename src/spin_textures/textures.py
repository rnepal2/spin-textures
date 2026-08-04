"""Analytic spin texture generators.

These functions intentionally avoid micromagnetic dynamics. They generate smooth maps
from a 2D plane into unit spin vectors so topology can be explored directly.
"""

from __future__ import annotations

import math
from collections.abc import Callable

from .models import Spin, TextureParams


TextureSampler = Callable[[float, float, TextureParams], Spin]


def clamp(value: float, low: float, high: float) -> float:
    return max(low, min(high, value))


def smoothstep(edge0: float, edge1: float, value: float) -> float:
    if edge0 == edge1:
        return 1.0 if value >= edge1 else 0.0
    t = clamp((value - edge0) / (edge1 - edge0), 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def normalize(spin: Spin) -> Spin:
    norm = math.sqrt(spin.nx * spin.nx + spin.ny * spin.ny + spin.nz * spin.nz)
    if norm == 0:
        return Spin(0.0, 0.0, 1.0)
    return Spin(spin.nx / norm, spin.ny / norm, spin.nz / norm)


def rotate_y(spin: Spin, angle: float) -> Spin:
    c = math.cos(angle)
    s = math.sin(angle)
    return Spin(c * spin.nx + s * spin.nz, spin.ny, -s * spin.nx + c * spin.nz)


def rotate_z(spin: Spin, angle: float) -> Spin:
    c = math.cos(angle)
    s = math.sin(angle)
    return Spin(c * spin.nx - s * spin.ny, s * spin.nx + c * spin.ny, spin.nz)


def deterministic_noise(x: float, y: float, channel: float) -> float:
    seed = math.sin(x * 127.1 + y * 311.7 + channel * 74.7) * 43758.5453123
    return 2.0 * (seed - math.floor(seed)) - 1.0


def apply_perturbations(spin: Spin, x: float, y: float, params: TextureParams) -> Spin:
    perturbed = spin
    if params.noise > 0:
        amp = params.noise
        perturbed = Spin(
            spin.nx + amp * deterministic_noise(x, y, 0.0),
            spin.ny + amp * deterministic_noise(x, y, 1.0),
            spin.nz + amp * deterministic_noise(x, y, 2.0),
        )
    if params.background_tilt:
        perturbed = rotate_y(perturbed, params.background_tilt)
    return normalize(perturbed)


def local_coordinates(x: float, y: float, params: TextureParams) -> tuple[float, float, float, float]:
    ellipticity = max(0.2, params.ellipticity)
    lx = (x - params.displacement_x) / ellipticity
    ly = (y - params.displacement_y) * ellipticity
    r = math.hypot(lx, ly)
    phi = math.atan2(ly, lx)
    return lx, ly, r, phi


def radial_wall_theta(r: float, params: TextureParams) -> float:
    wall = max(0.025, params.wall_width)
    edge0 = max(0.0, params.radius - wall)
    edge1 = params.radius + wall
    return math.pi * smoothstep(edge0, edge1, r)


def skyrmion_base(x: float, y: float, params: TextureParams, anti: bool = False) -> Spin:
    _, _, r, phi = local_coordinates(x, y, params)
    theta = radial_wall_theta(r, params)
    winding = -params.vorticity if anti else params.vorticity
    azimuth = winding * phi + params.helicity
    spin = Spin(
        math.sin(theta) * math.cos(azimuth),
        math.sin(theta) * math.sin(azimuth),
        params.polarity * math.cos(theta),
    )
    return apply_perturbations(spin, x, y, params)


def sample_skyrmion(x: float, y: float, params: TextureParams) -> Spin:
    return skyrmion_base(x, y, params)


def sample_antiskyrmion(x: float, y: float, params: TextureParams) -> Spin:
    return skyrmion_base(x, y, params, anti=True)


def sample_meron(x: float, y: float, params: TextureParams) -> Spin:
    _, _, r, phi = local_coordinates(x, y, params)
    wall = max(0.025, params.wall_width)
    transition = smoothstep(max(0.0, params.radius - wall), params.radius + wall, r)
    theta = 0.5 * math.pi * transition
    azimuth = params.vorticity * phi + params.helicity
    spin = Spin(
        math.sin(theta) * math.cos(azimuth),
        math.sin(theta) * math.sin(azimuth),
        params.polarity * math.cos(theta),
    )
    return apply_perturbations(spin, x, y, params)


def sample_bimeron(x: float, y: float, params: TextureParams) -> Spin:
    spin = skyrmion_base(x, y, params)
    spin = rotate_y(spin, math.pi / 2.0)
    spin = rotate_z(spin, params.helicity * 0.35)
    return apply_perturbations(spin, x, y, params)


def sample_skyrmionium(x: float, y: float, params: TextureParams) -> Spin:
    _, _, r, phi = local_coordinates(x, y, params)
    outer = params.radius + max(0.04, params.wall_width) * 1.85
    theta = 2.0 * math.pi * smoothstep(0.0, outer, r)
    azimuth = params.vorticity * phi + params.helicity
    spin = Spin(
        math.sin(theta) * math.cos(azimuth),
        math.sin(theta) * math.sin(azimuth),
        params.polarity * math.cos(theta),
    )
    return apply_perturbations(spin, x, y, params)


def sample_domain_wall(x: float, y: float, params: TextureParams) -> Spin:
    lx, _, _, _ = local_coordinates(x, y, params)
    wall = max(0.025, params.wall_width)
    nz = params.polarity * math.tanh(lx / wall)
    transverse = math.sqrt(max(0.0, 1.0 - nz * nz))
    spin = Spin(
        transverse * math.cos(params.helicity),
        transverse * math.sin(params.helicity),
        nz,
    )
    return apply_perturbations(spin, x, y, params)


def sample_vortex(x: float, y: float, params: TextureParams) -> Spin:
    _, _, r, phi = local_coordinates(x, y, params)
    core = math.exp(-(r / max(0.05, params.radius * 0.42)) ** 2)
    nz = params.polarity * core
    transverse = math.sqrt(max(0.0, 1.0 - nz * nz))
    azimuth = params.vorticity * phi + params.helicity + math.pi / 2.0
    spin = Spin(transverse * math.cos(azimuth), transverse * math.sin(azimuth), nz)
    return apply_perturbations(spin, x, y, params)


SAMPLERS: dict[str, TextureSampler] = {
    "skyrmion": sample_skyrmion,
    "antiskyrmion": sample_antiskyrmion,
    "meron": sample_meron,
    "bimeron": sample_bimeron,
    "skyrmionium": sample_skyrmionium,
    "domain-wall": sample_domain_wall,
    "vortex": sample_vortex,
}


def sample_spin(kind: str, x: float, y: float, params: TextureParams | None = None) -> Spin:
    if params is None:
        params = TextureParams()
    if kind not in SAMPLERS:
        raise ValueError(f"unknown texture kind: {kind}")
    return SAMPLERS[kind](x, y, params)


def generate_texture(
    kind: str,
    params: TextureParams | None = None,
    *,
    size: int = 101,
    extent: float = 1.35,
) -> list[list[Spin]]:
    if params is None:
        params = TextureParams()
    grid: list[list[Spin]] = []
    step = (2.0 * extent) / (size - 1)
    for j in range(size):
        y = -extent + j * step
        row: list[Spin] = []
        for i in range(size):
            x = -extent + i * step
            row.append(sample_spin(kind, x, y, params))
        grid.append(row)
    return grid
