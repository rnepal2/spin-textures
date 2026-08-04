import { ArrowRight, BookMarked, Braces, CircleDot, Grid3X3, Sigma } from 'lucide-react'
import katex from 'katex'
import 'katex/dist/katex.min.css'

import {
  METHODOLOGY_REFERENCE_IDS,
  referencesFor,
} from '../data/references'

const REFERENCES = referencesFor(METHODOLOGY_REFERENCE_IDS)

function renderLatex(math: string, displayMode: boolean) {
  return {
    __html: katex.renderToString(math, {
      displayMode,
      strict: 'error',
      throwOnError: true,
    }),
  }
}

function BlockMath({ math }: { math: string }) {
  return <div className="math-block" dangerouslySetInnerHTML={renderLatex(math, true)} />
}

function InlineMath({ math }: { math: string }) {
  return <span className="math-inline" dangerouslySetInnerHTML={renderLatex(math, false)} />
}

function FormulaCard({
  eyebrow,
  formula,
  note,
}: {
  eyebrow: string
  formula: string
  note: string
}) {
  return (
    <article className="formula-card">
      <span>{eyebrow}</span>
      <BlockMath math={formula} />
      <p>{note}</p>
    </article>
  )
}

function ReferenceShelf({
  label,
  references,
}: {
  label: string
  references: ReturnType<typeof referencesFor>
}) {
  return (
    <section className="reference-shelf">
      <header>
        <BookMarked size={17} />
        <strong>{label}</strong>
        <span>{references.length} sources</span>
      </header>
      <div>
        {references.map((reference, index) => (
          <a href={reference.href} key={reference.href} rel="noreferrer" target="_blank">
            <em>{String(index + 1).padStart(2, '0')}</em>
            <span>
              <strong>{reference.title}</strong>
              <small>{reference.authors} · {reference.venue}</small>
            </span>
            <ArrowRight size={14} />
          </a>
        ))}
      </div>
    </section>
  )
}

export function MethodsPage() {
  return (
    <div className="methods-page">
      <header className="methods-heading">
        <div>
          <span>Methods · analytic model</span>
          <h1>Spin texture methods</h1>
          <p>
            Analytic unit-vector fields, lattice topology, and the numerical conventions used by
            the interactive atlas.
          </p>
        </div>
      </header>

      <section className="ansatz-hero">
        <div className="ansatz-copy">
          <span>Axisymmetric ansatz</span>
          <strong>One field, three interpretable parameters</strong>
          <div className="symbol-pills">
            <span><InlineMath math="p=m_z(0)" /> core polarity</span>
            <span><InlineMath math="v" /> vorticity</span>
            <span><InlineMath math="\gamma" /> helicity</span>
          </div>
        </div>
        <div className="ansatz-equation">
          <BlockMath math={'\\mathbf m=(\\sin\\theta\\cos(w\\phi+\\gamma),\\;\\sin\\theta\\sin(w\\phi+\\gamma),\\;p\\cos\\theta)'} />
          <div>
            <span><InlineMath math="\theta(0)=0" /></span>
            <span><InlineMath math="\theta(\infty)=\pi" /></span>
            <span><InlineMath math="w=+v" /> skyrmion</span>
            <span><InlineMath math="w=-v" /> antiskyrmion</span>
          </div>
        </div>
      </section>

      <section className="formula-grid">
        <FormulaCard
          eyebrow="continuum density"
          formula={'q(x,y)=\\frac{1}{4\\pi}\\,\\mathbf m\\cdot(\\partial_x\\mathbf m\\times\\partial_y\\mathbf m)'}
          note="Central differences evaluate the displayed density away from the outermost sites."
        />
        <FormulaCard
          eyebrow="total charge"
          formula={'Q=\\int q\\,dx\\,dy=\\frac{pw}{2}\\left[\\cos\\theta(0)-\\cos\\theta(\\infty)\\right]'}
          note="With this boundary profile: Q=pv for a skyrmion and Q=−pv for an antiskyrmion."
        />
        <FormulaCard
          eyebrow="lattice estimator"
          formula={'\\begin{aligned}D&=1+\\mathbf a\\cdot\\mathbf b+\\mathbf b\\cdot\\mathbf c+\\mathbf c\\cdot\\mathbf a\\\\ \\Omega_{\\triangle}&=2\\,\\operatorname{atan2}[\\mathbf a\\cdot(\\mathbf b\\times\\mathbf c),D]\\\\ Q_{\\Omega}&=\\frac{1}{4\\pi}\\sum_{\\triangle}\\Omega_{\\triangle}\\end{aligned}'}
          note="The headline Q uses oriented triangle solid angles; QFD remains visible as a cross-check."
        />
      </section>

      <section className="convention-board">
        <header>
          <div>
            <span>Adopted sign convention</span>
            <strong>Polarity is the texture core direction <InlineMath math="p=m_z(0)" /></strong>
          </div>
        </header>
        <div className="convention-table">
          <div><span>texture</span><span>far field</span><span>charge</span></div>
          <div><strong>Skyrmion</strong><span><InlineMath math="m_z(\infty)=-p" /></span><strong><InlineMath math="Q=pv" /></strong></div>
          <div><strong>Antiskyrmion</strong><span><InlineMath math="m_z(\infty)=-p" /></span><strong><InlineMath math="Q=-pv" /></strong></div>
          <div><strong>Meron</strong><span><InlineMath math="m_z(\infty)=0" /></span><strong><InlineMath math="Q\simeq pv/2" /></strong></div>
          <div><strong>Bimeron</strong><span>in-plane rotation</span><strong><InlineMath math="Q=pv" /></strong></div>
          <div><strong>Skyrmionium</strong><span>same pole</span><strong><InlineMath math="Q=0" /></strong></div>
        </div>
      </section>

      <section className="methods-pipeline" aria-label="Computation pipeline">
        {[
          [CircleDot, '01', 'Generate', 'analytic m(x,y)'],
          [Grid3X3, '02', 'Sample', '100 × 100 lattice'],
          [Braces, '03', 'Differentiate', 'q(x,y) + local terms'],
          [Sigma, '04', 'Integrate', 'QΩ + QFD'],
        ].map(([Icon, number, title, detail]) => (
          <article key={String(number)}>
            <Icon size={19} />
            <span>{String(number)}</span>
            <strong>{String(title)}</strong>
            <small>{String(detail)}</small>
          </article>
        ))}
      </section>

      <section className="energy-strip">
        <span>Comparative energy diagnostics</span>
        <InlineMath math={'|\\nabla\\mathbf m|^2'} />
        <InlineMath math={'1-m_z^2'} />
        <InlineMath math={'m_z\\nabla\\cdot\\mathbf m-(\\mathbf m\\cdot\\nabla)m_z'} />
        <InlineMath math={'\\mathbf m\\cdot(\\nabla\\times\\mathbf m)'} />
        <small>dimensionless proxies · not material-calibrated energies</small>
      </section>

      <section className="method-boundary">
        <strong>Model boundary</strong>
        <span>analytic ansatz</span>
        <span>finite square domain</span>
        <span>deterministic perturbations</span>
        <em>excludes relaxation, thermal sampling, nucleation, and time dynamics</em>
      </section>

      <ReferenceShelf label="References" references={REFERENCES} />
    </div>
  )
}
