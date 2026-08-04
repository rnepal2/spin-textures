import type { Spin } from '../types'

export function clamp(value: number, low: number, high: number) {
  return Math.max(low, Math.min(high, value))
}

export function smoothstep(edge0: number, edge1: number, value: number) {
  if (edge0 === edge1) return value >= edge1 ? 1 : 0
  const t = clamp((value - edge0) / (edge1 - edge0), 0, 1)
  return t * t * (3 - 2 * t)
}

export function normalize(spin: Spin): Spin {
  const norm = Math.hypot(spin.nx, spin.ny, spin.nz)
  if (norm === 0) return { nx: 0, ny: 0, nz: 1 }
  return { nx: spin.nx / norm, ny: spin.ny / norm, nz: spin.nz / norm }
}

export function dot(a: Spin, b: Spin) {
  return a.nx * b.nx + a.ny * b.ny + a.nz * b.nz
}

export function cross(a: Spin, b: Spin): Spin {
  return {
    nx: a.ny * b.nz - a.nz * b.ny,
    ny: a.nz * b.nx - a.nx * b.nz,
    nz: a.nx * b.ny - a.ny * b.nx,
  }
}

export function sub(a: Spin, b: Spin): Spin {
  return { nx: a.nx - b.nx, ny: a.ny - b.ny, nz: a.nz - b.nz }
}

export function mul(a: Spin, scalar: number): Spin {
  return { nx: a.nx * scalar, ny: a.ny * scalar, nz: a.nz * scalar }
}

export function rotateY(spin: Spin, angle: number): Spin {
  const c = Math.cos(angle)
  const s = Math.sin(angle)
  return {
    nx: c * spin.nx + s * spin.nz,
    ny: spin.ny,
    nz: -s * spin.nx + c * spin.nz,
  }
}

export function rotateZ(spin: Spin, angle: number): Spin {
  const c = Math.cos(angle)
  const s = Math.sin(angle)
  return {
    nx: c * spin.nx - s * spin.ny,
    ny: s * spin.nx + c * spin.ny,
    nz: spin.nz,
  }
}

