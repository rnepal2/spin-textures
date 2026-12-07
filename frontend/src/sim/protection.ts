import type { Spin, SpinGrid } from '../types'

export type GeometryExperiment = 'deform' | 'escape'

export const SAMPLE_COUNT = 41
export const GRID_EXTENT = 1.35
export const SUPPORT_RADIUS = 0.68
const SIZE = 81

export function deformation(experiment: GeometryExperiment, fraction: number) {
  return {
    stretch: experiment === 'deform' ? 1 + 0.8 * fraction : 1,
    shift: experiment === 'escape' ? (GRID_EXTENT + SUPPORT_RADIUS + 0.05) * fraction : 0,
  }
}

export function protectionGrid(experiment: GeometryExperiment, fraction: number): SpinGrid {
  const { stretch, shift } = deformation(experiment, fraction)
  const spins: Spin[] = []
  for (let j = 0; j < SIZE; j += 1) {
    const y = (2 * j / (SIZE - 1) - 1) * GRID_EXTENT * stretch
    for (let i = 0; i < SIZE; i += 1) {
      const x = ((2 * i / (SIZE - 1) - 1) * GRID_EXTENT - shift) / stretch
      const r = Math.hypot(x, y) / SUPPORT_RADIUS
      if (r >= 1) {
        spins.push({ nx: 0, ny: 0, nz: 1 })
        continue
      }
      // The radial profile joins the fixed background with zero first and second derivatives.
      const theta = Math.PI * (1 - r * (15 - 10 * r * r + 3 * r ** 4) / 8)
      const phi = Math.atan2(y, x)
      spins.push({
        nx: Math.sin(theta) * Math.cos(phi),
        ny: Math.sin(theta) * Math.sin(phi),
        nz: Math.cos(theta),
      })
    }
  }
  return { size: SIZE, extent: GRID_EXTENT, spins }
}
