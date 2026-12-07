import { useEffect, useState } from 'react'

import type { Route } from '../types'
import { isTextureId } from '../data/atlas'

function parseHash(): Route {
  const raw = window.location.hash.replace(/^#\/?/, '')
  const parts = raw.split('/').filter(Boolean)
  if (parts.length === 0) return { name: 'explore', id: 'skyrmion' }
  if (parts[0] === 'compare') return { name: 'compare' }
  if (parts[0] === 'methodology') return { name: 'methodology' }
  if (parts[0] === 'research') return { name: 'research' }
  if (['explore', 'object'].includes(parts[0]) && parts[1] && isTextureId(parts[1])) {
    return { name: 'explore', id: parts[1] }
  }
  if (parts[0] === 'atlas' || parts[0] === 'playground' || parts[0] === 'explore') {
    return { name: 'explore', id: 'skyrmion' }
  }
  return { name: 'explore', id: 'skyrmion' }
}

export function useHashRoute() {
  const [route, setRoute] = useState<Route>(() => parseHash())
  useEffect(() => {
    const onHashChange = () => setRoute(parseHash())
    window.addEventListener('hashchange', onHashChange)
    return () => window.removeEventListener('hashchange', onHashChange)
  }, [])
  return route
}
