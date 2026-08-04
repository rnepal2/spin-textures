import type { ReactNode } from 'react'

type PanelProps = {
  title: string
  eyebrow?: string
  children: ReactNode
  actions?: ReactNode
  className?: string
}

export function Panel({ title, eyebrow, children, actions, className = '' }: PanelProps) {
  return (
    <section className={`panel ${className}`}>
      <div className="panel-header">
        <div>
          {eyebrow ? <p className="panel-eyebrow">{eyebrow}</p> : null}
          <h2>{title}</h2>
        </div>
        {actions ? <div className="panel-actions">{actions}</div> : null}
      </div>
      {children}
    </section>
  )
}

