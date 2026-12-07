import { useEffect, useRef } from 'react'
import * as THREE from 'three'
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js'

import type { Spin, SpinGrid, TopologyMetrics } from '../types'
import { useCanvasSize } from '../hooks/useCanvasSize'
import { clamp } from '../sim/vector'
import researchTheme from '../data/researchTheme.json'

export type FieldViewMode = 'spin' | 'magnetization' | 'density'
export type CameraPreset = 'oblique' | 'top'

type FieldCanvasProps = {
  grid: SpinGrid
  metrics?: TopologyMetrics
  densityScale?: number
  fitTopView?: boolean
  researchPalette?: boolean
  arrows?: boolean
  compact?: boolean
  mode?: FieldViewMode
  cameraPreset?: CameraPreset
  resetToken?: number
  probeEnabled?: boolean
  selectedProbe?: { i: number; j: number }
  onProbe?: (i: number, j: number) => void
}

type ViewerState = {
  renderer: THREE.WebGLRenderer
  scene: THREE.Scene
  camera: THREE.PerspectiveCamera
  controls: OrbitControls
  fieldGroup: THREE.Group
  arrowGroup: THREE.Group
  plane: THREE.Mesh<THREE.PlaneGeometry, THREE.MeshStandardMaterial>
  gridHelper: THREE.GridHelper
  marker: THREE.Group
  texture: THREE.DataTexture | null
  render: () => void
}

const PLANE_SIZE = 4.8
const BASE_NORMAL = new THREE.Vector3(0, 1, 0)
const legacyColors = {
  spinDown: new THREE.Color('#ff315d'),
  spinZero: new THREE.Color('#f4f1ea'),
  spinUp: new THREE.Color('#2478ff'),
  densityNegative: new THREE.Color('#1a93cc'),
  densityZero: new THREE.Color('#11151b'),
  densityPositive: new THREE.Color('#e34a68'),
}
type FieldColors = typeof legacyColors
const researchColors: FieldColors = {
  spinDown: new THREE.Color(researchTheme.dark.spin_down),
  spinZero: new THREE.Color(researchTheme.dark.spin_zero),
  spinUp: new THREE.Color(researchTheme.dark.spin_up),
  densityNegative: new THREE.Color(researchTheme.dark.density_negative),
  densityZero: new THREE.Color(researchTheme.dark.bg),
  densityPositive: new THREE.Color(researchTheme.dark.density_positive),
}

function createArrowMatcap() {
  const size = 64
  const data = new Uint8Array(size * size * 4)
  const light = new THREE.Vector3(-0.45, 0.65, 0.62).normalize()
  const halfVector = light.clone().add(new THREE.Vector3(0, 0, 1)).normalize()

  for (let y = 0; y < size; y += 1) {
    for (let x = 0; x < size; x += 1) {
      const nx = (x / (size - 1)) * 2 - 1
      const ny = (y / (size - 1)) * 2 - 1
      const radiusSquared = nx * nx + ny * ny
      const nz = Math.sqrt(Math.max(0, 1 - radiusSquared))
      const normal = new THREE.Vector3(nx, ny, nz).normalize()
      const diffuse = Math.max(0, normal.dot(light))
      const specular = Math.pow(Math.max(0, normal.dot(halfVector)), 24)
      const rim = Math.pow(1 - nz, 2.2)
      const shade = radiusSquared > 1 ? 0.36 : 0.5 + diffuse * 0.48 + specular * 0.32 + rim * 0.08
      const index = (y * size + x) * 4
      data[index] = Math.min(255, Math.round(236 * shade))
      data[index + 1] = Math.min(255, Math.round(244 * shade))
      data[index + 2] = Math.min(255, Math.round(255 * shade))
      data[index + 3] = 255
    }
  }

  const texture = new THREE.DataTexture(data, size, size, THREE.RGBAFormat)
  texture.colorSpace = THREE.SRGBColorSpace
  texture.needsUpdate = true
  return texture
}

const ARROW_MATCAP = createArrowMatcap()

function spinColor(spin: Spin, colors: FieldColors) {
  const value = clamp((spin.nz + 1) / 2, 0, 1)
  if (value < 0.5) return colors.spinDown.clone().lerp(colors.spinZero, value * 2)
  return colors.spinZero.clone().lerp(colors.spinUp, (value - 0.5) * 2)
}

function densityColor(value: number, maxAbs: number, colors: FieldColors) {
  const normalized = clamp(value / Math.max(maxAbs, 1e-9), -1, 1)
  if (normalized < 0) {
    return colors.densityZero.clone().lerp(colors.densityNegative, Math.pow(-normalized, 0.72))
  }
  return colors.densityZero.clone().lerp(colors.densityPositive, Math.pow(normalized, 0.72))
}

function disposeMaterial(material: THREE.Material | THREE.Material[]) {
  if (Array.isArray(material)) material.forEach((entry) => entry.dispose())
  else material.dispose()
}

function clearArrowGroup(group: THREE.Group) {
  for (const child of [...group.children]) {
    group.remove(child)
    if (child instanceof THREE.Mesh || child instanceof THREE.InstancedMesh) {
      child.geometry.dispose()
      disposeMaterial(child.material)
    }
  }
}

function colorTexture(
  grid: SpinGrid,
  metrics: TopologyMetrics | undefined,
  mode: FieldViewMode,
  densityScale: number | undefined,
  colors: FieldColors,
) {
  const data = new Uint8Array(grid.size * grid.size * 4)
  const maxAbs = densityScale ?? (metrics
    ? Math.max(Math.abs(metrics.qMin), Math.abs(metrics.qMax), 1e-9)
    : 1)

  for (let index = 0; index < grid.spins.length; index += 1) {
    const spin = grid.spins[index]
    const i = index % grid.size
    const j = Math.floor(index / grid.size)
    const textureIndex = (grid.size - 1 - j) * grid.size + i
    let color: THREE.Color
    if (mode === 'density' && metrics) {
      color = densityColor(metrics.density[index] ?? 0, maxAbs, colors)
    } else {
      color = spinColor(spin, colors)
      if (mode === 'spin') color.lerp(colors.spinZero, 0.5)
    }
    // DataTexture is sRGB-coded; research colors were interpolated in linear RGB.
    if (colors === researchColors) color.convertLinearToSRGB()
    data[textureIndex * 4] = Math.round(color.r * 255)
    data[textureIndex * 4 + 1] = Math.round(color.g * 255)
    data[textureIndex * 4 + 2] = Math.round(color.b * 255)
    data[textureIndex * 4 + 3] = 255
  }

  const texture = new THREE.DataTexture(data, grid.size, grid.size, THREE.RGBAFormat)
  texture.colorSpace = THREE.SRGBColorSpace
  texture.minFilter = THREE.LinearFilter
  texture.magFilter = THREE.LinearFilter
  texture.needsUpdate = true
  return texture
}

function buildArrows(state: ViewerState, grid: SpinGrid, compact: boolean, visible: boolean, colors: FieldColors) {
  clearArrowGroup(state.arrowGroup)
  if (!visible) return

  const targetAcross = compact ? 23 : 41
  const stride = Math.max(1, Math.round(grid.size / targetAcross))
  const samples: Array<{ i: number; j: number; spin: Spin }> = []
  for (let j = Math.floor(stride / 2); j < grid.size; j += stride) {
    for (let i = Math.floor(stride / 2); i < grid.size; i += stride) {
      samples.push({ i, j, spin: grid.spins[j * grid.size + i] })
    }
  }

  const radialSegments = compact ? 6 : 8
  const shaftGeometry = new THREE.CylinderGeometry(1, 1, 1, radialSegments, 1, true)
  const headGeometry = new THREE.ConeGeometry(1, 1, radialSegments + 2, 1)
  const shaftMaterial = new THREE.MeshMatcapMaterial({
    matcap: ARROW_MATCAP,
    toneMapped: false,
    vertexColors: true,
  })
  const headMaterial = new THREE.MeshBasicMaterial({
    toneMapped: false,
    vertexColors: true,
  })
  const shafts = new THREE.InstancedMesh(shaftGeometry, shaftMaterial, samples.length)
  const heads = new THREE.InstancedMesh(headGeometry, headMaterial, samples.length)
  shafts.name = 'spin-shafts'
  heads.name = 'spin-heads'

  const dummy = new THREE.Object3D()
  const direction = new THREE.Vector3()
  const base = new THREE.Vector3()
  const quaternion = new THREE.Quaternion()
  const samplePitch = (PLANE_SIZE * stride) / Math.max(1, grid.size - 1)
  const length = samplePitch * (compact ? 0.88 : 0.94)
  const shaftLength = length * 0.64
  const headLength = length * 0.36
  const shaftRadius = Math.max(0.008, samplePitch * 0.055)
  const headRadius = Math.max(0.022, samplePitch * 0.18)

  samples.forEach(({ i, j, spin }, index) => {
    const x = (i / (grid.size - 1) - 0.5) * PLANE_SIZE
    const z = -(j / (grid.size - 1) - 0.5) * PLANE_SIZE
    direction.set(spin.nx, spin.nz * 1.08, -spin.ny).normalize()
    quaternion.setFromUnitVectors(BASE_NORMAL, direction)
    const lift = 0.035 + Math.max(0, -direction.y) * length * 0.98
    base.set(x, lift, z)

    dummy.quaternion.copy(quaternion)
    dummy.position.copy(base).addScaledVector(direction, shaftLength / 2)
    dummy.scale.set(shaftRadius, shaftLength, shaftRadius)
    dummy.updateMatrix()
    shafts.setMatrixAt(index, dummy.matrix)

    dummy.position.copy(base).addScaledVector(direction, shaftLength + headLength / 2)
    dummy.scale.set(headRadius, headLength, headRadius)
    dummy.updateMatrix()
    heads.setMatrixAt(index, dummy.matrix)

    const color = spinColor(spin, colors)
    shafts.setColorAt(index, color)
    heads.setColorAt(index, color.clone().offsetHSL(0, 0.02, 0.08))
  })

  shafts.instanceMatrix.needsUpdate = true
  heads.instanceMatrix.needsUpdate = true
  if (shafts.instanceColor) shafts.instanceColor.needsUpdate = true
  if (heads.instanceColor) heads.instanceColor.needsUpdate = true
  shafts.computeBoundingSphere()
  heads.computeBoundingSphere()
  state.arrowGroup.add(shafts, heads)
}

function setCamera(state: ViewerState, preset: CameraPreset) {
  state.camera.up.set(0, 1, 0)
  if (preset === 'top') {
    state.camera.position.set(0.001, 7.8, 0.001)
    state.camera.up.set(0, 0, -1)
    state.controls.target.set(0, 0, 0)
  } else {
    state.camera.position.set(4.8, 4.35, 5.7)
    state.controls.target.set(0, -0.22, 0)
  }
  state.camera.lookAt(state.controls.target)
  state.controls.update()
  state.render()
}

export function FieldCanvas({
  grid,
  metrics,
  densityScale,
  fitTopView = false,
  researchPalette = false,
  arrows = true,
  compact = false,
  mode = 'spin',
  cameraPreset = 'oblique',
  resetToken = 0,
  probeEnabled = false,
  selectedProbe,
  onProbe,
}: FieldCanvasProps) {
  const colors = researchPalette ? researchColors : legacyColors
  const canvasRef = useRef<HTMLCanvasElement | null>(null)
  const viewerRef = useRef<ViewerState | null>(null)
  const gridRef = useRef(grid)
  const probeEnabledRef = useRef(probeEnabled)
  const onProbeRef = useRef(onProbe)
  const { ref: setWrapRef, size } = useCanvasSize<HTMLDivElement>()

  useEffect(() => {
    gridRef.current = grid
  }, [grid])

  useEffect(() => {
    probeEnabledRef.current = probeEnabled
  }, [probeEnabled])

  useEffect(() => {
    onProbeRef.current = onProbe
  }, [onProbe])

  useEffect(() => {
    const canvas = canvasRef.current
    const mount = canvas?.parentElement
    if (!canvas || !mount) return

    const width = Math.max(1, mount.clientWidth)
    const height = Math.max(1, mount.clientHeight)
    const renderer = new THREE.WebGLRenderer({
      antialias: true,
      canvas,
      powerPreference: 'high-performance',
      preserveDrawingBuffer: true,
    })
    renderer.outputColorSpace = THREE.SRGBColorSpace
    renderer.toneMapping = THREE.ACESFilmicToneMapping
    renderer.toneMappingExposure = 1.04
    renderer.setClearColor('#0d0e10', 1)
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2))
    renderer.setSize(width, height, false)

    const scene = new THREE.Scene()
    scene.background = new THREE.Color('#0d0e10')
    const camera = new THREE.PerspectiveCamera(compact ? 34 : 32, width / height, 0.1, 40)
    const controls = new OrbitControls(camera, canvas)
    controls.enableDamping = false
    controls.enablePan = false
    controls.enableZoom = !compact
    controls.enableRotate = !compact
    controls.minDistance = 4.2
    controls.maxDistance = 11
    controls.maxPolarAngle = Math.PI * 0.495

    const fieldGroup = new THREE.Group()
    const arrowGroup = new THREE.Group()
    fieldGroup.add(arrowGroup)
    scene.add(fieldGroup)

    const planeGeometry = new THREE.PlaneGeometry(PLANE_SIZE, PLANE_SIZE)
    planeGeometry.rotateX(-Math.PI / 2)
    const planeMaterial = new THREE.MeshStandardMaterial({
      color: '#f4f1ea',
      roughness: 0.86,
      metalness: 0,
      side: THREE.DoubleSide,
    })
    const plane = new THREE.Mesh(planeGeometry, planeMaterial)
    plane.name = 'spin-plane'
    plane.position.y = -0.005
    fieldGroup.add(plane)

    const gridHelper = new THREE.GridHelper(PLANE_SIZE, 16, '#5e6470', '#a6a8aa')
    gridHelper.position.y = 0.003
    ;(gridHelper.material as THREE.Material).transparent = true
    ;(gridHelper.material as THREE.Material).opacity = compact ? 0.09 : 0.13
    fieldGroup.add(gridHelper)

    const marker = new THREE.Group()
    const markerRing = new THREE.Mesh(
      new THREE.TorusGeometry(0.105, 0.014, 10, 36),
      new THREE.MeshBasicMaterial({ color: '#111214', depthTest: false }),
    )
    markerRing.rotation.x = -Math.PI / 2
    const markerDot = new THREE.Mesh(
      new THREE.SphereGeometry(0.028, 14, 10),
      new THREE.MeshBasicMaterial({ color: '#ffffff', depthTest: false }),
    )
    marker.add(markerRing, markerDot)
    marker.renderOrder = 20
    marker.visible = false
    fieldGroup.add(marker)

    const hemisphere = new THREE.HemisphereLight('#f8fbff', '#38302b', 1.8)
    const key = new THREE.DirectionalLight('#ffffff', 3.4)
    key.position.set(-3.4, 7.2, 4.8)
    const fill = new THREE.DirectionalLight('#b9d3ff', 1.65)
    fill.position.set(5.2, 3.6, -3.4)
    const rim = new THREE.DirectionalLight('#ff8c79', 1.05)
    rim.position.set(-4.5, 2.4, -5.4)
    scene.add(hemisphere, key, fill, rim)

    const render = () => renderer.render(scene, camera)
    const state: ViewerState = {
      renderer,
      scene,
      camera,
      controls,
      fieldGroup,
      arrowGroup,
      plane,
      gridHelper,
      marker,
      texture: null,
      render,
    }
    viewerRef.current = state
    controls.addEventListener('change', render)

    const raycaster = new THREE.Raycaster()
    const pointer = new THREE.Vector2()
    let pointerStart = { x: 0, y: 0 }
    let dragged = false

    const handlePointerDown = (event: PointerEvent) => {
      pointerStart = { x: event.clientX, y: event.clientY }
      dragged = false
    }
    const handlePointerMove = (event: PointerEvent) => {
      if (Math.hypot(event.clientX - pointerStart.x, event.clientY - pointerStart.y) > 5) dragged = true
    }
    const handlePointerUp = (event: PointerEvent) => {
      if (dragged || !probeEnabledRef.current) return
      const rect = canvas.getBoundingClientRect()
      pointer.x = ((event.clientX - rect.left) / rect.width) * 2 - 1
      pointer.y = -((event.clientY - rect.top) / rect.height) * 2 + 1
      raycaster.setFromCamera(pointer, camera)
      const hit = raycaster.intersectObject(plane, false)[0]
      if (!hit) return
      const activeGrid = gridRef.current
      const i = Math.round(clamp(hit.point.x / PLANE_SIZE + 0.5, 0, 1) * (activeGrid.size - 1))
      const j = Math.round(clamp(-hit.point.z / PLANE_SIZE + 0.5, 0, 1) * (activeGrid.size - 1))
      onProbeRef.current?.(i, j)
    }
    canvas.addEventListener('pointerdown', handlePointerDown)
    canvas.addEventListener('pointermove', handlePointerMove)
    canvas.addEventListener('pointerup', handlePointerUp)

    setCamera(state, cameraPreset)

    return () => {
      canvas.removeEventListener('pointerdown', handlePointerDown)
      canvas.removeEventListener('pointermove', handlePointerMove)
      canvas.removeEventListener('pointerup', handlePointerUp)
      controls.removeEventListener('change', render)
      controls.dispose()
      state.texture?.dispose()
      clearArrowGroup(arrowGroup)
      planeGeometry.dispose()
      planeMaterial.dispose()
      gridHelper.geometry.dispose()
      disposeMaterial(gridHelper.material as THREE.Material)
      markerRing.geometry.dispose()
      disposeMaterial(markerRing.material)
      markerDot.geometry.dispose()
      disposeMaterial(markerDot.material)
      renderer.dispose()
      viewerRef.current = null
    }
    // The renderer is intentionally persistent; grid changes update buffers below.
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [])

  useEffect(() => {
    const state = viewerRef.current
    if (!state || size.width <= 1 || size.height <= 1) return
    state.renderer.setSize(size.width, size.height, false)
    state.camera.aspect = size.width / size.height
    const topHalfSpan = (PLANE_SIZE * 0.55) / Math.min(state.camera.aspect, 1)
    state.camera.fov = fitTopView && cameraPreset === 'top'
      ? THREE.MathUtils.radToDeg(2 * Math.atan(topHalfSpan / 7.8))
      : compact ? 34 : 32
    state.camera.updateProjectionMatrix()
    state.render()
  }, [cameraPreset, compact, fitTopView, size.height, size.width])

  useEffect(() => {
    const state = viewerRef.current
    if (!state) return
    state.texture?.dispose()
    state.texture = colorTexture(grid, metrics, mode, densityScale, colors)
    const background = researchPalette ? researchTheme.dark.bg : '#0d0e10'
    state.scene.background = new THREE.Color(background)
    state.renderer.setClearColor(background, 1)
    state.plane.material.map = state.texture
    state.plane.material.emissiveMap = mode === 'density' ? state.texture : null
    state.plane.material.emissive.set(mode === 'density' ? '#3a3a3a' : '#000000')
    state.plane.material.emissiveIntensity = mode === 'density' ? 0.46 : 0
    state.plane.material.needsUpdate = true
    state.gridHelper.visible = mode !== 'density'
    buildArrows(state, grid, compact, arrows && mode !== 'density', colors)
    state.render()
  }, [arrows, colors, compact, densityScale, grid, metrics, mode, researchPalette])

  useEffect(() => {
    const state = viewerRef.current
    if (!state) return
    setCamera(state, cameraPreset)
  }, [cameraPreset, resetToken])

  useEffect(() => {
    const state = viewerRef.current
    if (!state || !selectedProbe) return
    const x = (selectedProbe.i / (grid.size - 1) - 0.5) * PLANE_SIZE
    const z = -(selectedProbe.j / (grid.size - 1) - 0.5) * PLANE_SIZE
    state.marker.position.set(x, 0.025, z)
    state.marker.visible = probeEnabled
    state.render()
  }, [grid.size, probeEnabled, selectedProbe])

  return (
    <div
      ref={setWrapRef}
      className={`canvas-wrap webgl-wrap ${probeEnabled ? 'probe-active' : ''}`}
      data-view-mode={mode}
    >
      <canvas ref={canvasRef} aria-label="Spin texture canvas" tabIndex={0} />
    </div>
  )
}
