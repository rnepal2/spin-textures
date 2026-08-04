import type { Spin, SpinGrid, TopologyMetrics } from '../types'
import { clamp, cross, dot, mul, sub } from './vector'

function at(grid: SpinGrid, i: number, j: number): Spin {
  return grid.spins[j * grid.size + i]
}

function triangleSolidAngle(a: Spin, b: Spin, c: Spin) {
  const numerator = dot(a, cross(b, c))
  const denominator = 1 + dot(a, b) + dot(b, c) + dot(c, a)
  return 2 * Math.atan2(numerator, denominator)
}

function computeSolidAngleQ(grid: SpinGrid) {
  let total = 0
  for (let j = 0; j < grid.size - 1; j += 1) {
    for (let i = 0; i < grid.size - 1; i += 1) {
      const a = at(grid, i, j)
      const b = at(grid, i + 1, j)
      const c = at(grid, i + 1, j + 1)
      const d = at(grid, i, j + 1)
      total += triangleSolidAngle(a, b, c)
      total += triangleSolidAngle(a, c, d)
    }
  }
  return total / (4 * Math.PI)
}

function computeBoundaryCoherence(grid: SpinGrid) {
  const edge: Spin[] = []
  const n = grid.size
  for (let i = 0; i < n; i += 1) {
    edge.push(at(grid, i, 0), at(grid, i, n - 1))
  }
  for (let j = 1; j < n - 1; j += 1) {
    edge.push(at(grid, 0, j), at(grid, n - 1, j))
  }
  const mean: Spin = {
    nx: edge.reduce((sum, spin) => sum + spin.nx, 0) / edge.length,
    ny: edge.reduce((sum, spin) => sum + spin.ny, 0) / edge.length,
    nz: edge.reduce((sum, spin) => sum + spin.nz, 0) / edge.length,
  }
  const spread =
    edge.reduce((sum, spin) => sum + Math.acos(clamp(dot(spin, mean), -1, 1)), 0) / edge.length
  return Math.max(0, 1 - spread / Math.PI)
}

function computeMaxNeighborAngle(grid: SpinGrid) {
  let maxAngle = 0
  for (let j = 0; j < grid.size; j += 1) {
    for (let i = 0; i < grid.size; i += 1) {
      const current = at(grid, i, j)
      if (i + 1 < grid.size) {
        maxAngle = Math.max(maxAngle, Math.acos(clamp(dot(current, at(grid, i + 1, j)), -1, 1)))
      }
      if (j + 1 < grid.size) {
        maxAngle = Math.max(maxAngle, Math.acos(clamp(dot(current, at(grid, i, j + 1)), -1, 1)))
      }
    }
  }
  return maxAngle
}

export function computeTopology(grid: SpinGrid): TopologyMetrics {
  const density = new Array(grid.size * grid.size).fill(0)
  const spacing = (2 * grid.extent) / (grid.size - 1)
  let finiteDifferenceQ = 0
  let qMin = Number.POSITIVE_INFINITY
  let qMax = Number.NEGATIVE_INFINITY

  for (let j = 1; j < grid.size - 1; j += 1) {
    for (let i = 1; i < grid.size - 1; i += 1) {
      const dx = mul(sub(at(grid, i + 1, j), at(grid, i - 1, j)), 1 / (2 * spacing))
      const dy = mul(sub(at(grid, i, j + 1), at(grid, i, j - 1)), 1 / (2 * spacing))
      const value = dot(at(grid, i, j), cross(dx, dy)) / (4 * Math.PI)
      density[j * grid.size + i] = value
      finiteDifferenceQ += value * spacing * spacing
      qMin = Math.min(qMin, value)
      qMax = Math.max(qMax, value)
    }
  }

  return {
    density,
    finiteDifferenceQ,
    solidAngleQ: computeSolidAngleQ(grid),
    qMin: Number.isFinite(qMin) ? qMin : 0,
    qMax: Number.isFinite(qMax) ? qMax : 0,
    boundaryCoherence: computeBoundaryCoherence(grid),
    maxNeighborAngle: computeMaxNeighborAngle(grid),
  }
}

