import { clamp } from '../sim/vector'

function parseRgb(value: string) {
  const match = /rgb\((\d+),\s*(\d+),\s*(\d+)\)/.exec(value)
  if (!match) return [255, 255, 255]
  return [Number(match[1]), Number(match[2]), Number(match[3])]
}

export function densityColor(value: number, maxAbs: number) {
  if (maxAbs <= 1e-8) return '#0a1020'
  const t = Math.pow(clamp(Math.abs(value) / maxAbs, 0, 1), 0.62)
  if (value >= 0) {
    const r = Math.round(10 + t * 250)
    const g = Math.round(16 + t * 112)
    const b = Math.round(32 + t * 110)
    return `rgb(${r}, ${g}, ${b})`
  }
  const r = Math.round(10 + t * 20)
  const g = Math.round(16 + t * 184)
  const b = Math.round(32 + t * 223)
  return `rgb(${r}, ${g}, ${b})`
}

export function rgbFromCss(value: string) {
  if (value.startsWith('rgb')) return parseRgb(value)
  if (value.startsWith('#')) {
    const hex = value.slice(1)
    const full =
      hex.length === 3
        ? hex
            .split('')
            .map((char) => char + char)
            .join('')
        : hex
    return [0, 2, 4].map((index) => Number.parseInt(full.slice(index, index + 2), 16))
  }
  return [255, 255, 255]
}
