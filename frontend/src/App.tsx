import { lazy, Suspense } from 'react'

import './App.css'
import { Topbar } from './components/Topbar'
import { useHashRoute } from './hooks/useHashRoute'
import { ComparePage } from './pages/ComparePage'
import { ExplorePage } from './pages/ExplorePage'

const MethodsPage = lazy(() =>
  import('./pages/MethodsPage').then((module) => ({ default: module.MethodsPage })),
)
const ResearchPage = lazy(() =>
  import('./pages/ResearchPage').then((module) => ({ default: module.ResearchPage })),
)

function App() {
  const route = useHashRoute()

  return (
    <div className="app-shell">
      <Topbar route={route} />
      <main className="app-main">
        {route.name === 'explore' ? <ExplorePage id={route.id} key={route.id} /> : null}
        {route.name === 'compare' ? <ComparePage /> : null}
        {route.name === 'research' ? (
          <Suspense fallback={null}>
            <ResearchPage />
          </Suspense>
        ) : null}
        {route.name === 'methodology' ? (
          <Suspense fallback={null}>
            <MethodsPage />
          </Suspense>
        ) : null}
      </main>
    </div>
  )
}

export default App
