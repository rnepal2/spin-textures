import { useMemo, useState } from 'react'
import {
  ArrowLeftRight,
  Atom,
  BookOpen,
  ChevronDown,
  Crosshair,
  Gauge,
  Layers3,
  Move3D,
  Palette,
  RotateCcw,
  Sigma,
  SlidersHorizontal,
  Waves,
} from 'lucide-react'

import { ATLAS, ATLAS_BY_ID } from '../data/atlas'
import { referencesFor } from '../data/references'
import type { TextureId, TextureParams } from '../types'
import { computeResearchObservables } from '../sim/observables'
import { horizontalProfile, sampleProbe } from '../sim/probe'
import { generateTexture, mergeParams } from '../sim/textures'
import { computeTopology } from '../sim/topology'
import {
  FieldCanvas,
  type CameraPreset,
  type FieldViewMode,
} from '../components/FieldCanvas'
import { Panel } from '../components/Panel'
import { ParameterControls } from '../components/ParameterControls'
import { ResearchDiagnosticsPanel } from '../components/ResearchDiagnosticsPanel'
import { SpinProbePanel } from '../components/SpinProbePanel'
import { TopologyDashboard } from '../components/TopologyDashboard'

type ObjectExplorerProps = {
  id: TextureId
}

type InspectorTab = 'parameters' | 'topology' | 'probe' | 'research'

const VIEW_TOOLS: Array<{
  id: FieldViewMode
  label: string
  icon: typeof Move3D
}> = [
  { id: 'spin', label: '3D spins', icon: Move3D },
  { id: 'magnetization', label: 'm_z surface', icon: Palette },
  { id: 'density', label: 'q density', icon: Waves },
]

const CAMERA_PRESETS: Array<{ id: CameraPreset; label: string }> = [
  { id: 'oblique', label: 'Oblique' },
  { id: 'top', label: 'Top' },
]

const INSPECTOR_TABS: Array<{
  id: InspectorTab
  icon: typeof Move3D
  label: string
}> = [
  { id: 'parameters', icon: SlidersHorizontal, label: 'Parameters' },
  { id: 'topology', icon: Sigma, label: 'Topology' },
  { id: 'probe', icon: Crosshair, label: 'Probe' },
  { id: 'research', icon: Layers3, label: 'Research' },
]

function useTextureState(id: TextureId) {
  const initial = useMemo(() => mergeParams(ATLAS_BY_ID[id].parameters), [id])
  const [params, setParams] = useState<TextureParams>(initial)

  const reset = () => setParams(mergeParams(ATLAS_BY_ID[id].parameters))
  return { params, setParams, reset }
}

function ResearchInspector({
  id,
  grid,
  metrics,
  params,
  onOpenDiagnostics,
}: {
  id: TextureId
  grid: ReturnType<typeof generateTexture>
  metrics: ReturnType<typeof computeTopology>
  params: TextureParams
  onOpenDiagnostics: () => void
}) {
  const meta = ATLAS_BY_ID[id]
  const observables = computeResearchObservables(id, grid, metrics, params)
  const references = referencesFor(meta.references)
  const spacing = (2 * grid.extent) / (grid.size - 1)

  const revealDiagnostics = () => {
    onOpenDiagnostics()
    window.setTimeout(() => {
      document.getElementById('research-diagnostics')?.scrollIntoView({ behavior: 'smooth' })
    }, 0)
  }

  return (
    <div className="research-inspector">
      <section>
        <span className="inspector-kicker">model scope</span>
        <strong>Normalized analytic ansatz</strong>
        <p>
          The displayed field is sampled directly from a closed-form texture model. No energy minimization or LLG time integration is applied.
        </p>
      </section>
      <dl>
        <div><dt>Lattice</dt><dd>{grid.size} × {grid.size}</dd></div>
        <div><dt>Spacing Δx</dt><dd>{spacing.toFixed(4)}</dd></div>
        <div><dt>Estimator mismatch</dt><dd>{observables.qMismatch.toFixed(4)}</dd></div>
        <div><dt>Resolution gate</dt><dd>{observables.resolutionStatus}</dd></div>
        <div><dt>Helicity class</dt><dd>{observables.helicityClass}</dd></div>
        <div><dt>DMI compatibility</dt><dd>{observables.dmiCompatibility}</dd></div>
      </dl>
      <div className="inspector-sources">
        <span className="inspector-kicker">model provenance</span>
        {references.map((reference) => (
          <a href={reference.href} key={reference.href} rel="noreferrer" target="_blank">
            <strong>{reference.authors}</strong>
            <small>{reference.venue}</small>
          </a>
        ))}
      </div>
      <button className="diagnostics-jump" type="button" onClick={revealDiagnostics}>
        <Gauge size={15} />
        Open convergence and robustness deck
      </button>
    </div>
  )
}

export function ExplorePage({ id }: ObjectExplorerProps) {
  const meta = ATLAS_BY_ID[id]
  const { params, setParams, reset } = useTextureState(id)
  const gridSize = 100
  const grid = useMemo(() => generateTexture(id, params, gridSize), [gridSize, id, params])
  const metrics = useMemo(() => computeTopology(grid), [grid])
  const [viewMode, setViewMode] = useState<FieldViewMode>('spin')
  const [cameraPreset, setCameraPreset] = useState<CameraPreset>('oblique')
  const [cameraResetToken, setCameraResetToken] = useState(0)
  const [probeEnabled, setProbeEnabled] = useState(false)
  const [inspectorTab, setInspectorTab] = useState<InspectorTab>('parameters')
  const [diagnosticsOpen, setDiagnosticsOpen] = useState(false)
  const [probeIndex, setProbeIndex] = useState(() => ({
    i: Math.floor(gridSize / 2),
    j: Math.floor(gridSize / 2),
  }))

  const probe = useMemo(
    () => sampleProbe(grid, metrics, probeIndex.i, probeIndex.j),
    [grid, metrics, probeIndex.i, probeIndex.j],
  )
  const profile = useMemo(
    () => horizontalProfile(grid, metrics, probeIndex.j),
    [grid, metrics, probeIndex.j],
  )

  const enableProbe = () => {
    setProbeEnabled((current) => !current)
    setInspectorTab('probe')
  }

  const resetView = () => {
    setCameraPreset('oblique')
    setCameraResetToken((value) => value + 1)
  }

  return (
    <div className="object-explorer studio-page">
      <header className="studio-heading">
        <div>
          <span className="studio-kicker">
            Interactive spin specimen
          </span>
          <h1>{meta.name}</h1>
          <p>{meta.explanation}</p>
        </div>
        <div className="heading-actions">
          <a className="icon-link" href="#/compare">
            <ArrowLeftRight size={16} />
            Compare
          </a>
          <a className="icon-link" href="#/methodology">
            <BookOpen size={16} />
            Methods
          </a>
        </div>
      </header>

      <div className="studio-workspace">
        <aside className="texture-library" aria-label="Spin texture library">
          <div className="library-heading">
            <div>
              <span>Texture library</span>
              <strong>{ATLAS.length} analytic fields</strong>
            </div>
            <Atom size={18} />
          </div>
          <nav className="texture-list">
            {ATLAS.map((item) => (
              <a
                className={item.id === id ? 'texture-item active' : 'texture-item'}
                href={`#/explore/${item.id}`}
                key={item.id}
              >
                <span className={`texture-glyph ${item.id}`} aria-hidden="true"><i /></span>
                <span>
                  <strong>{item.name}</strong>
                  <small>{item.chargeClass}</small>
                </span>
                <em className={item.id === 'vortex' ? 'boundary-tag' : undefined}>
                  {item.expectedCharge}
                </em>
              </a>
            ))}
          </nav>
          <div className="library-legend">
            <strong>*</strong>
            <span>Q depends on the boundary spin configuration.</span>
          </div>
        </aside>

        <section className="specimen-panel">
          <header className="specimen-header">
            <div>
              <span>{meta.chargeClass}</span>
              <strong>{meta.name}</strong>
            </div>
            <div className="camera-presets" aria-label="Camera presets">
              {CAMERA_PRESETS.map((preset) => (
                <button
                  className={cameraPreset === preset.id ? 'active' : ''}
                  key={preset.id}
                  type="button"
                  onClick={() => setCameraPreset(preset.id)}
                >
                  {preset.label}
                </button>
              ))}
            </div>
          </header>

          <div className="studio-stage">
            <div className="viewer-tool-rail" aria-label="Visualization tools">
              {VIEW_TOOLS.map((tool) => {
                const Icon = tool.icon
                return (
                  <button
                    aria-label={tool.label}
                    aria-pressed={viewMode === tool.id}
                    className={viewMode === tool.id ? 'active' : ''}
                    key={tool.id}
                    title={tool.label}
                    type="button"
                    onClick={() => setViewMode(tool.id)}
                  >
                    <Icon size={18} />
                    <span>{tool.label}</span>
                  </button>
                )
              })}
              <button
                aria-label="Local probe"
                aria-pressed={probeEnabled}
                className={probeEnabled ? 'active' : ''}
                title="Local probe"
                type="button"
                onClick={enableProbe}
              >
                <Crosshair size={18} />
                <span>Probe</span>
              </button>
              <button aria-label="Reset camera" title="Reset camera" type="button" onClick={resetView}>
                <RotateCcw size={18} />
                <span>Reset</span>
              </button>
            </div>

            <FieldCanvas
              cameraPreset={cameraPreset}
              grid={grid}
              metrics={metrics}
              mode={viewMode}
              onProbe={(i, j) => {
                setProbeIndex({ i, j })
                setInspectorTab('probe')
              }}
              probeEnabled={probeEnabled}
              resetToken={cameraResetToken}
              selectedProbe={probeIndex}
            />

            <div className="stage-label">
              <span>{viewMode === 'spin' ? 'S_z-colored vector field' : viewMode === 'magnetization' ? 'Magnetization surface m_z' : 'Topological density q(x,y)'}</span>
              <strong>{grid.size} × {grid.size} lattice</strong>
            </div>

            {probeEnabled ? (
              <div className="stage-probe-card">
                <Crosshair size={15} />
                <div>
                  <span>site [{probe.i}, {probe.j}]</span>
                  <strong>m<sub>z</sub> {probe.spin.nz.toFixed(3)} · q {probe.qDensity.toExponential(2)}</strong>
                </div>
              </div>
            ) : null}

            <div className={`field-color-key ${viewMode}`}>
              <span>{viewMode === 'density' ? 'negative q' : 'S_z = −1'}</span>
              <i />
              <span>{viewMode === 'density' ? 'positive q' : 'S_z = +1'}</span>
            </div>
          </div>

          <footer className="specimen-status">
            <div><span>Total charge</span><strong>Q {metrics.solidAngleQ.toFixed(4)}</strong></div>
            <div><span>FD estimator</span><strong>{metrics.finiteDifferenceQ.toFixed(4)}</strong></div>
            <div><span>Boundary</span><strong>{(metrics.boundaryCoherence * 100).toFixed(1)}%</strong></div>
            <div><span>Max neighbor Δθ</span><strong>{(metrics.maxNeighborAngle * 180 / Math.PI).toFixed(1)}°</strong></div>
          </footer>
        </section>

        <aside className="studio-inspector">
          <header className="inspector-heading">
            <div>
              <span>Live inspector</span>
              <strong>{meta.expectedCharge}</strong>
            </div>
            <Sigma size={19} />
          </header>
          <div className="inspector-tabs" role="tablist" aria-label="Inspector views">
            {INSPECTOR_TABS.map(({ id: tab, icon: Icon, label }) => (
              <button
                aria-selected={inspectorTab === tab}
                className={inspectorTab === tab ? 'active' : ''}
                key={tab}
                role="tab"
                type="button"
                onClick={() => setInspectorTab(tab)}
              >
                <Icon size={15} />
                <span>{label}</span>
              </button>
            ))}
          </div>
          <div className="inspector-body">
            {inspectorTab === 'parameters' ? (
              <ParameterControls
                params={params}
                stressMode
                onChange={setParams}
                onReset={reset}
              />
            ) : null}
            {inspectorTab === 'topology' ? (
              <TopologyDashboard grid={grid} meta={meta} metrics={metrics} params={params} />
            ) : null}
            {inspectorTab === 'probe' ? (
              <SpinProbePanel
                enabled={probeEnabled}
                onEnable={enableProbe}
                probe={probe}
                profile={profile}
              />
            ) : null}
            {inspectorTab === 'research' ? (
              <ResearchInspector
                id={id}
                grid={grid}
                metrics={metrics}
                params={params}
                onOpenDiagnostics={() => setDiagnosticsOpen(true)}
              />
            ) : null}
          </div>
        </aside>
      </div>

      <div id="research-diagnostics">
        <button
          aria-expanded={diagnosticsOpen}
          className="diagnostics-disclosure"
          type="button"
          onClick={() => setDiagnosticsOpen((current) => !current)}
        >
          <span>
            <small>Research diagnostics</small>
            <strong>Convergence, robustness, energy and reproducibility</strong>
          </span>
          <ChevronDown size={18} />
        </button>
        {diagnosticsOpen ? (
          <Panel
            className="research-diagnostics-panel"
            eyebrow="research deck"
            title="Convergence, robustness, energy and provenance"
          >
            <ResearchDiagnosticsPanel kind={id} grid={grid} meta={meta} metrics={metrics} params={params} />
          </Panel>
        ) : null}
      </div>
    </div>
  )
}
