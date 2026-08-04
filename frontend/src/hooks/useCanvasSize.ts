import { useLayoutEffect, useState } from 'react'

export function useCanvasSize<T extends HTMLElement>() {
  const [node, setNode] = useState<T | null>(null)
  const [size, setSize] = useState({ width: 320, height: 320 })

  useLayoutEffect(() => {
    if (!node) return
    const update = () => {
      const rect = node.getBoundingClientRect()
      setSize({ width: Math.max(1, rect.width), height: Math.max(1, rect.height) })
    }
    update()
    const observer = new ResizeObserver(update)
    observer.observe(node)
    return () => observer.disconnect()
  }, [node])

  return { ref: setNode, size }
}

