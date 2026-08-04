"""Data models for analytic spin textures."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Spin:
    nx: float
    ny: float
    nz: float


@dataclass(frozen=True)
class TextureParams:
    radius: float = 0.48
    wall_width: float = 0.16
    helicity: float = 0.0
    polarity: int = 1
    vorticity: int = 1
    ellipticity: float = 1.0
    displacement_x: float = 0.0
    displacement_y: float = 0.0
    noise: float = 0.0
    background_tilt: float = 0.0

