import { Atom, BookOpen, Columns3, Compass, FlaskConical } from 'lucide-react'

import type { Route } from '../types'

const NAV_ITEMS = [
  { href: '#/explore/skyrmion', label: 'Explore', icon: Compass, route: 'explore' },
  { href: '#/compare', label: 'Compare', icon: Columns3, route: 'compare' },
  { href: '#/research', label: 'Research', icon: FlaskConical, route: 'research' },
  { href: '#/methodology', label: 'Methods', icon: BookOpen, route: 'methodology' },
] as const

export function Topbar({ route }: { route: Route }) {
  return (
    <header className="app-topbar">
      <a className="topbar-brand" href="#/">
        <span className="brand-mark"><Atom size={21} /></span>
        <span>
          <strong>Spin Texture Atlas</strong>
          <small>interactive topology laboratory</small>
        </span>
      </a>

      <nav className="topbar-nav" aria-label="Primary navigation">
        {NAV_ITEMS.map((item) => {
          const Icon = item.icon
          return (
            <a
              className={route.name === item.route ? 'active' : ''}
              href={item.href}
              key={item.href}
            >
              <Icon size={16} />
              <span>{item.label}</span>
            </a>
          )
        })}
      </nav>
    </header>
  )
}
