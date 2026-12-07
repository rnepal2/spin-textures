import { useState } from 'react'
import { ArrowUpRight } from 'lucide-react'
import pilots from '../data/researchPilots.json'

const root = 'https://github.com/rnepal2/spin-textures/blob/feature/skyrmion-research/research/skyrmion-dynamics/'
const experiments = [
  { key: 'heat', label: 'Heat', doc: 'thermal_notes.md' },
  { key: 'torque', label: 'Spin torque', doc: 'current_report.md' },
  { key: 'defect', label: 'Defects', doc: 'defect_gate.md' },
  { key: 'phase', label: 'Equilibrium', doc: 'PHASE_RELAXATION.md' },
] as const

function range(values: number[]) {
  return values.map((v) => v.toFixed(2)).join('–')
}

function Counts() {
  const heat = pilots.heat
  const base = heat.cohorts[0]
  return (
    <>
      <h3>Heat: count losses and survivors</h3>
      <p>
        At {base.temperature_K} K, these are the sustained losses of winding in independent
        trajectories. Each start was relaxed at its own field before the noise was applied.
      </p>
      <dl className="field-gate-bounds">
        {heat.cohorts.map((c) => (
          <div key={c.field_T}>
            <dt>{c.field_T} T perpendicular bias</dt>
            <dd>{c.events} of {c.n} <small>{c.window_ps} ps observable onset window</small></dd>
          </div>
        ))}
      </dl>
      <p className="protection-note">
        Loss requires |Q| below 0.5 across observations spanning 2 ps. Intact trajectories are
        censored, not assigned infinite lifetimes. This small {heat.shape.join(' × ')} periodic
        simulation does not measure the edge-escape rate.
      </p>
    </>
  )
}

function Torque() {
  const t = pilots.torque
  return (
    <>
      <h3>Spin torque: transport is not annihilation</h3>
      <p>
        Under the same {t.pulse_ps} ps pulse at 4 T, with {t.recovery_ps} ps of recovery,
        the open strip lost the skyrmion while its periodic counterpart moved and kept winding.
      </p>
      <dl className="field-gate-bounds">
        <div><dt>Open across strip</dt><dd>Q ≈ {t.open_Q}<small>Winding exited through the edge</small></dd></div>
        <div><dt>Periodic across strip</dt><dd>Q = −1<small>{t.periodic_transverse_nm.toFixed(2)} nm transverse motion</small></dd></div>
      </dl>
      <p className="protection-note">
        The modeled damping-like torque has a 1 T field-equivalent amplitude; it is neither
        the external magnetic field nor a calibrated current density. This is a mechanism test, not a device threshold.
      </p>
    </>
  )
}

function Defect() {
  const d = pilots.defect
  return (
    <>
      <h3>A defect can pin position without changing winding</h3>
      <p>
        A synthetic patch of weaker easy-axis anisotropy attracted the drive-free skyrmion at
        4 T while Q stayed −1. Its pinned configuration was {Math.abs(d.energy_shift_meV).toFixed(2)} meV
        lower than the clean reference skyrmion.
      </p>
      <dl className="field-gate-bounds">
        <div><dt>Clean continuation</dt><dd>{range(d.clean_bracket_T)} T</dd></div>
        <div><dt>Soft-patch continuation</dt><dd>{range(d.soft_bracket_T)} T</dd></div>
      </dl>
      <p className="protection-note">
        The brackets compare relaxed retention and loss in matched periodic tests. Neither
        bracket is a measured switching field; the energy shift is not a depinning barrier.
      </p>
    </>
  )
}

function Equilibrium() {
  const p = pilots.phase
  return (
    <>
      <h3>Equilibrium phases are a separate question</h3>
      <p>
        A phase diagram compares the energies of candidate ground states. It does not
        tell us how long an isolated skyrmion survives. The continuum benchmarks use the
        paper&apos;s dimensionless units, not the tesla and meV of the atomistic strips.
        At normalized anisotropy {p.sample_a} and field {p.sample_h}, the relaxed skyrmion
        lattice had energy {p.sample_skx.toFixed(6)} versus {p.sample_square.toFixed(6)}
        for the square candidate.
      </p>
      <dl className="field-gate-bounds">
        <div><dt>Rashba cycloid pitch</dt><dd>{p.rashba_pitch.toFixed(2)}<small>Zero field and anisotropy</small></dd></div>
        <div><dt>Mixed-DMI cycloid pitch</dt><dd>{p.mixed_pitch.toFixed(2)}<small>5:1 ratio, same normalized units</small></dd></div>
      </dl>
      <p className="protection-note">
        Reference values and selected relaxed candidates are benchmarks, not full reproduced phase maps.
      </p>
    </>
  )
}

export function ResearchInterventions() {
  const [idx, setIdx] = useState(0)
  const selected = experiments[idx]
  return (
    <section className="research-field-gate" aria-labelledby="interventions-title">
      <div className="field-gate-caption">First simulation series</div>
      <h2 id="interventions-title">What makes a skyrmion survive?</h2>
      <div className="research-pilot-controls" role="group" aria-label="Choose a research result">
        {experiments.map(({key,label}, i) => (
          <button key={key} type="button" aria-pressed={i===idx} onClick={() => setIdx(i)}>{label}</button>
        ))}
      </div>
      <div className="research-pilot-readout" aria-live="polite">
        {selected.key === 'heat' && <Counts/>}
        {selected.key === 'torque' && <Torque/>}
        {selected.key === 'defect' && <Defect/>}
        {selected.key === 'phase' && <Equilibrium/>}
        <a className="research-pilot-methods" href={root + selected.doc} target="_blank" rel="noreferrer">
          Data and methods <ArrowUpRight size={13}/>
        </a>
      </div>
    </section>
  )
}
