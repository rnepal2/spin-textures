import type { Spin, SpinGrid, TopologyMetrics } from '../types'
import { clamp } from './vector'

export type SpinProbe = {
  i: number
  j: number
  x: number
  y: number
  spin: Spin
  theta: number
  phi: number
  qDensity: number
  meanNeighborAngle: number
  maxNeighborAngle: number
  exchangeRoughness: number
  easyAxisCost: number
  interfacialDmi: number
  bulkDmi: number
}

export type ProfilePoint = {
  coordinate: number
  mz: number
  qDensity: number
}

function at(grid: SpinGrid, i: number, j: number) {
  return grid.spins[j * grid.size + i]
}

function dot(a: Spin, b: Spin) {
  return a.nx * b.nx + a.ny * b.ny + a.nz * b.nz
}

function derivative(a: Spin, b: Spin, scale: number): Spin {
  return {
    nx: (a.nx - b.nx) * scale,
    ny: (a.ny - b.ny) * scale,
    nz: (a.nz - b.nz) * scale,
  }
}

export function sampleProbe(
  grid: SpinGrid,
  metrics: TopologyMetrics,
  inputI: number,
  inputJ: number,
): SpinProbe {
  const i = Math.round(clamp(inputI, 0, grid.size - 1))
  const j = Math.round(clamp(inputJ, 0, grid.size - 1))
  const spin = at(grid, i, j)
  const spacing = (2 * grid.extent) / (grid.size - 1)
  const x = -grid.extent + i * spacing
  const y = -grid.extent + j * spacing
  const neighbors: Spin[] = []

  if (i > 0) neighbors.push(at(grid, i - 1, j))
  if (i + 1 < grid.size) neighbors.push(at(grid, i + 1, j))
  if (j > 0) neighbors.push(at(grid, i, j - 1))
  if (j + 1 < grid.size) neighbors.push(at(grid, i, j + 1))

  const angles = neighbors.map((neighbor) => Math.acos(clamp(dot(spin, neighbor), -1, 1)))
  const exchangeRoughness =
    neighbors.reduce((total, neighbor) => total + (1 - clamp(dot(spin, neighbor), -1, 1)), 0) /
    Math.max(1, neighbors.length)

  const left = at(grid, Math.max(0, i - 1), j)
  const right = at(grid, Math.min(grid.size - 1, i + 1), j)
  const down = at(grid, i, Math.max(0, j - 1))
  const up = at(grid, i, Math.min(grid.size - 1, j + 1))
  const dxScale = 1 / (Math.max(1, Math.min(grid.size - 1, i + 1) - Math.max(0, i - 1)) * spacing)
  const dyScale = 1 / (Math.max(1, Math.min(grid.size - 1, j + 1) - Math.max(0, j - 1)) * spacing)
  const dx = derivative(right, left, dxScale)
  const dy = derivative(up, down, dyScale)
  const interfacialDmi =
    spin.nz * (dx.nx + dy.ny) - (spin.nx * dx.nz + spin.ny * dy.nz)
  const bulkDmi =
    spin.nx * dy.nz - spin.ny * dx.nz + spin.nz * (dx.ny - dy.nx)

  return {
    i,
    j,
    x,
    y,
    spin,
    theta: Math.acos(clamp(spin.nz, -1, 1)),
    phi: Math.atan2(spin.ny, spin.nx),
    qDensity: metrics.density[j * grid.size + i] ?? 0,
    meanNeighborAngle: angles.reduce((total, value) => total + value, 0) / Math.max(1, angles.length),
    maxNeighborAngle: Math.max(0, ...angles),
    exchangeRoughness,
    easyAxisCost: 1 - spin.nz * spin.nz,
    interfacialDmi,
    bulkDmi,
  }
}

export function horizontalProfile(
  grid: SpinGrid,
  metrics: TopologyMetrics,
  row: number,
): ProfilePoint[] {
  const j = Math.round(clamp(row, 0, grid.size - 1))
  const spacing = (2 * grid.extent) / (grid.size - 1)
  return Array.from({ length: grid.size }, (_, i) => ({
    coordinate: -grid.extent + i * spacing,
    mz: at(grid, i, j).nz,
    qDensity: metrics.density[j * grid.size + i] ?? 0,
  }))
}
