import { useEffect, useRef } from 'react'

import type { SpinGrid, TopologyMetrics } from '../types'
import { useCanvasSize } from '../hooks/useCanvasSize'
import { densityColor, rgbFromCss } from '../render/colors'

type DensityCanvasProps = {
  grid: SpinGrid
  metrics: TopologyMetrics
}

type Point = { x: number; y: number }

function interpolate(level: number, a: number, b: number) {
  if (a === b) return 0.5
  return (level - a) / (b - a)
}

function drawContours(
  ctx: CanvasRenderingContext2D,
  metrics: TopologyMetrics,
  size: number,
  width: number,
  height: number,
) {
  const maxAbs = Math.max(Math.abs(metrics.qMin), Math.abs(metrics.qMax), 1e-9)
  const levels = [-0.72, -0.46, -0.24, 0.24, 0.46, 0.72].map((value) => value * maxAbs)

  ctx.save()
  ctx.lineCap = 'round'
  ctx.lineJoin = 'round'

  for (const level of levels) {
    const strength = Math.abs(level) / maxAbs
    ctx.strokeStyle =
      level > 0
        ? `rgba(255, 121, 156, ${0.2 + strength * 0.36})`
        : `rgba(56, 189, 248, ${0.2 + strength * 0.36})`
    ctx.lineWidth = 0.75 + strength * 1.15

    for (let j = 0; j < size - 1; j += 1) {
      for (let i = 0; i < size - 1; i += 1) {
        const v00 = metrics.density[j * size + i]
        const v10 = metrics.density[j * size + i + 1]
        const v11 = metrics.density[(j + 1) * size + i + 1]
        const v01 = metrics.density[(j + 1) * size + i]
        const points: Point[] = []

        if ((v00 < level && v10 >= level) || (v00 >= level && v10 < level)) {
          points.push({ x: i + interpolate(level, v00, v10), y: j })
        }
        if ((v10 < level && v11 >= level) || (v10 >= level && v11 < level)) {
          points.push({ x: i + 1, y: j + interpolate(level, v10, v11) })
        }
        if ((v01 < level && v11 >= level) || (v01 >= level && v11 < level)) {
          points.push({ x: i + interpolate(level, v01, v11), y: j + 1 })
        }
        if ((v00 < level && v01 >= level) || (v00 >= level && v01 < level)) {
          points.push({ x: i, y: j + interpolate(level, v00, v01) })
        }

        if (points.length < 2) continue
        ctx.beginPath()
        ctx.moveTo((points[0].x / (size - 1)) * width, (points[0].y / (size - 1)) * height)
        ctx.lineTo((points[1].x / (size - 1)) * width, (points[1].y / (size - 1)) * height)
        ctx.stroke()
        if (points.length === 4) {
          ctx.beginPath()
          ctx.moveTo((points[2].x / (size - 1)) * width, (points[2].y / (size - 1)) * height)
          ctx.lineTo((points[3].x / (size - 1)) * width, (points[3].y / (size - 1)) * height)
          ctx.stroke()
        }
      }
    }
  }

  ctx.restore()
}

export function DensityCanvas({ grid, metrics }: DensityCanvasProps) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null)
  const { ref: setWrapRef, size } = useCanvasSize<HTMLDivElement>()

  useEffect(() => {
    const canvas = canvasRef.current
    if (!canvas) return
    const dpr = window.devicePixelRatio || 1
    canvas.width = Math.floor(size.width * dpr)
    canvas.height = Math.floor(size.height * dpr)
    const ctx = canvas.getContext('2d')
    if (!ctx) return
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0)
    ctx.clearRect(0, 0, size.width, size.height)

    const maxAbs = Math.max(Math.abs(metrics.qMin), Math.abs(metrics.qMax), 1e-9)
    const source = document.createElement('canvas')
    source.width = grid.size
    source.height = grid.size
    const sourceCtx = source.getContext('2d')
    if (!sourceCtx) return
    const image = sourceCtx.createImageData(grid.size, grid.size)

    for (let j = 0; j < grid.size; j += 1) {
      for (let i = 0; i < grid.size; i += 1) {
        const value = metrics.density[j * grid.size + i]
        const [r, g, b] = rgbFromCss(densityColor(value, maxAbs))
        const index = (j * grid.size + i) * 4
        image.data[index] = r
        image.data[index + 1] = g
        image.data[index + 2] = b
        image.data[index + 3] = 255
      }
    }
    sourceCtx.putImageData(image, 0, 0)

    ctx.imageSmoothingEnabled = true
    ctx.imageSmoothingQuality = 'high'
    ctx.drawImage(source, 0, 0, size.width, size.height)

    const radial = ctx.createRadialGradient(
      size.width / 2,
      size.height / 2,
      0,
      size.width / 2,
      size.height / 2,
      Math.max(size.width, size.height) * 0.7,
    )
    radial.addColorStop(0, 'rgba(255,255,255,0.05)')
    radial.addColorStop(0.58, 'rgba(5,8,13,0.02)')
    radial.addColorStop(1, 'rgba(0,0,0,0.42)')
    ctx.fillStyle = radial
    ctx.fillRect(0, 0, size.width, size.height)

    drawContours(ctx, metrics, grid.size, size.width, size.height)

    ctx.strokeStyle = 'rgba(226, 232, 240, 0.13)'
    ctx.lineWidth = 1
    ctx.beginPath()
    ctx.moveTo(size.width / 2, 0)
    ctx.lineTo(size.width / 2, size.height)
    ctx.moveTo(0, size.height / 2)
    ctx.lineTo(size.width, size.height / 2)
    ctx.stroke()

    ctx.strokeStyle = 'rgba(125, 211, 252, 0.12)'
    ctx.strokeRect(0.5, 0.5, size.width - 1, size.height - 1)
  }, [grid, metrics, size.height, size.width])

  return (
    <div ref={setWrapRef} className="canvas-wrap density-wrap">
      <canvas ref={canvasRef} aria-label="Topological charge density canvas" />
    </div>
  )
}

