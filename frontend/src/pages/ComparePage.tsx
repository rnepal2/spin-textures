import { useMemo, useState } from 'react'

import type { TextureId } from '../types'
import { ATLAS, ATLAS_BY_ID } from '../data/atlas'
import { generateTexture, mergeParams } from '../sim/textures'
import { computeTopology } from '../sim/topology'
import { DensityCanvas } from '../components/DensityCanvas'
import { FieldCanvas } from '../components/FieldCanvas'
import { Panel } from '../components/Panel'

type CompareSlot = 0 | 1

const DEFAULT_COMPARE: [TextureId, TextureId] = ['skyrmion', 'antiskyrmion']

export function ComparePage() {
  const [selected, setSelected] = useState<[TextureId, TextureId]>(DEFAULT_COMPARE)
  const [activeSlot, setActiveSlot] = useState<CompareSlot>(1)
  const rows = useMemo(
    () =>
      selected.map((id) => {
        const meta = ATLAS_BY_ID[id]
        const grid = generateTexture(id, mergeParams(meta.parameters), 75)
        const metrics = computeTopology(grid)
        return { meta, grid, metrics }
      }),
    [selected],
  )

  const maxAbs = Math.max(...rows.map(({ metrics }) => Math.abs(metrics.solidAngleQ)), 1)
  const qDelta = rows[1].metrics.solidAngleQ - rows[0].metrics.solidAngleQ

  const choose = (id: TextureId) => {
    const existing = selected.indexOf(id)
    if (existing >= 0) {
      setActiveSlot(existing as CompareSlot)
      return
    }
    setSelected((current) => {
      const next: [TextureId, TextureId] = [...current]
      next[activeSlot] = id
      return next
    })
    setActiveSlot(activeSlot === 0 ? 1 : 0)
  }

  return (
    <div className="page-stack">
      <div className="page-heading">
        <p className="microcopy">Compare</p>
        <h1>Two-texture comparison</h1>
        <p>
          Pick exactly two analytic textures and compare their spin fields, density maps, charge
          classes, boundary assumptions, and total winding numbers.
        </p>
      </div>

      <div className="compare-picker">
        <div className="compare-slots">
          {rows.map(({ meta, metrics }, index) => (
            <button
              className={activeSlot === index ? 'active' : ''}
              key={meta.id}
              type="button"
              onClick={() => setActiveSlot(index as CompareSlot)}
            >
              <span>{index === 0 ? 'A' : 'B'}</span>
              <strong>{meta.name}</strong>
              <small>Q {metrics.solidAngleQ.toFixed(3)}</small>
            </button>
          ))}
        </div>

        <div className="object-filter">
          {ATLAS.map((meta) => {
            const slot = selected.indexOf(meta.id)
            return (
              <button
                className={slot >= 0 ? 'active' : ''}
                key={meta.id}
                type="button"
                onClick={() => choose(meta.id)}
              >
                {slot >= 0 ? `${slot === 0 ? 'A' : 'B'} · ` : ''}
                {meta.shortName}
              </button>
            )
          })}
        </div>
      </div>

      <Panel title="Charge contrast" eyebrow="solid-angle estimator">
        <div className="bar-chart compact-bars" role="img" aria-label="Topological charge bar chart">
          {rows.map(({ meta, metrics }) => {
            const value = metrics.solidAngleQ
            const width = `${(Math.abs(value) / maxAbs) * 48}%`
            return (
              <div className="bar-row" key={meta.id}>
                <span>{meta.name}</span>
                <div className="bar-track">
                  <div className="zero-line" />
                  <div
                    className={value >= 0 ? 'bar positive' : 'bar negative'}
                    style={value >= 0 ? { left: '50%', width } : { right: '50%', width }}
                  />
                </div>
                <strong>{value.toFixed(3)}</strong>
              </div>
            )
          })}
          <div className="delta-row">
            <span>ΔQ B − A</span>
            <strong>{qDelta.toFixed(3)}</strong>
          </div>
        </div>
      </Panel>

      <div className="compare-grid pair">
        {rows.map(({ meta, grid, metrics }, index) => (
          <Panel
            key={meta.id}
            title={`${index === 0 ? 'A' : 'B'} · ${meta.name}`}
            eyebrow={meta.expectedCharge}
          >
            <div className="compare-panels">
              <FieldCanvas compact grid={grid} />
              <DensityCanvas grid={grid} metrics={metrics} />
            </div>
            <div className="compare-metrics">
              <div>
                <span>Charge class</span>
                <strong>{meta.chargeClass}</strong>
              </div>
              <div>
                <span>Boundary</span>
                <strong>{meta.boundary}</strong>
              </div>
              <div>
                <span>Solid-angle Q</span>
                <strong>{metrics.solidAngleQ.toFixed(3)}</strong>
              </div>
              <div>
                <span>Finite-diff Q</span>
                <strong>{metrics.finiteDifferenceQ.toFixed(3)}</strong>
              </div>
            </div>
          </Panel>
        ))}
      </div>
    </div>
  )
}
