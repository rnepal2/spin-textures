import { readFile } from 'node:fs/promises'
import { expect, test } from '@playwright/test'

async function readWebglStats(page: import('@playwright/test').Page) {
  return page.locator('canvas[aria-label="Spin texture canvas"]').first().evaluate((canvas) => {
    const gl = canvas.getContext('webgl2') ?? canvas.getContext('webgl')
    if (!gl) return { hash: 0, nonBlankFraction: 0, uniqueColors: 0 }
    const width = canvas.width
    const height = canvas.height
    const pixels = new Uint8Array(width * height * 4)
    gl.readPixels(0, 0, width, height, gl.RGBA, gl.UNSIGNED_BYTE, pixels)

    let nonBlank = 0
    let total = 0
    let hash = 2166136261
    const unique = new Set<string>()
    const stepX = Math.max(1, Math.floor(width / 36))
    const stepY = Math.max(1, Math.floor(height / 36))

    for (let y = 0; y < height; y += stepY) {
      for (let x = 0; x < width; x += stepX) {
        const index = (y * width + x) * 4
        const r = pixels[index]
        const g = pixels[index + 1]
        const b = pixels[index + 2]
        if (r + g + b > 36) nonBlank += 1
        total += 1
        unique.add(`${r >> 4}-${g >> 4}-${b >> 4}`)
        hash ^= r + (g << 8) + (b << 16)
        hash = Math.imul(hash, 16777619)
      }
    }

    return {
      hash: hash >>> 0,
      nonBlankFraction: nonBlank / total,
      uniqueColors: unique.size,
    }
  })
}

test('live atlas renders and responds to parameter changes', async ({ page }) => {
  test.setTimeout(60_000)
  const messages: string[] = []
  page.on('console', (message) => {
    if (message.text().includes('GPU stall due to ReadPixels')) return
    if (['error', 'warning'].includes(message.type())) {
      messages.push(`${message.type()}: ${message.text()}`)
    }
  })
  page.on('pageerror', (error) => messages.push(`pageerror: ${error.message}`))

  await page.goto('/')
  await expect(page.getByRole('link', { name: 'Explore' })).toBeVisible()
  await expect(page.locator('.topbar-nav').getByRole('link', { name: 'Atlas', exact: true })).toHaveCount(0)
  await expect(page.locator('.topbar-nav').getByRole('link', { name: 'Lab', exact: true })).toHaveCount(0)
  await expect(page.locator('h1').first()).toContainText('Skyrmion')
  await expect(page.locator('canvas[aria-label="Spin texture canvas"]').first()).toBeVisible()
  await expect(page.locator('.viewer-tool-rail')).toBeVisible()
  await expect(page.locator('.specimen-status')).toContainText('Q 1.000')
  await expect(page.locator('.stage-label')).toContainText('100 × 100 lattice')
  await expect(page.locator('.texture-item').filter({ hasText: 'Vortex' })).toContainText('Q*')
  await expect(page.locator('.library-legend')).toContainText(
    'Q depends on the boundary spin configuration.',
  )
  await expect(page.locator('.slider-row').filter({ hasText: 'Wall width' }).locator('strong')).toHaveText(
    '0.30',
  )
  await expect(
    page.locator('.slider-row').filter({ hasText: 'Wall width' }).locator('input'),
  ).toHaveAttribute('max', '0.5')
  const diagnosticsToggle = page.getByRole('button', { name: /Research diagnostics/ })
  await diagnosticsToggle.click()
  await expect(page.locator('.research-diagnostics-panel')).toContainText('Mesh convergence')
  await expect(page.locator('.research-diagnostics-panel')).toContainText('Noise margin')
  await expect(page.locator('.research-diagnostics-panel')).toContainText('Energy proxy')
  await expect(page.locator('.research-diagnostics-panel')).toContainText('Reproducibility export')
  await expect(page.locator('.source-chip-list a')).toHaveCount(4)
  const [jsonDownload] = await Promise.all([
    page.waitForEvent('download'),
    page.getByRole('button', { name: 'State JSON' }).click(),
  ])
  expect(jsonDownload.suggestedFilename()).toBe('spin-atlas-skyrmion-state.json')
  const jsonPath = await jsonDownload.path()
  if (!jsonPath) throw new Error('State JSON download path was not available')
  const state = JSON.parse(await readFile(jsonPath, 'utf8')) as {
    grid: { size: number }
    metrics: { solidAngleQ: number }
    model: { id: string }
    diagnostics: { energy: { exchange: number; preferredDmi: string } }
    schemaVersion: number
  }
  expect(state.schemaVersion).toBe(1)
  expect(state.model.id).toBe('skyrmion')
  expect(state.grid.size).toBe(100)
  expect(state.metrics.solidAngleQ).toBeGreaterThan(0.98)
  expect(state.diagnostics.energy.exchange).toBeGreaterThan(0)
  expect(state.diagnostics.energy.preferredDmi.length).toBeGreaterThan(0)

  const [csvDownload] = await Promise.all([
    page.waitForEvent('download'),
    page.getByRole('button', { name: 'Field CSV' }).click(),
  ])
  expect(csvDownload.suggestedFilename()).toBe('spin-atlas-skyrmion-field.csv')
  const csvPath = await csvDownload.path()
  if (!csvPath) throw new Error('Field CSV download path was not available')
  const csv = await readFile(csvPath, 'utf8')
  expect(csv.split('\n')[0]).toBe('i,j,x,y,nx,ny,nz,q_density')
  expect(csv.split('\n').length).toBeGreaterThan(7500)
  await diagnosticsToggle.click()
  await expect(page.locator('.research-diagnostics-panel')).toHaveCount(0)
  await page.waitForTimeout(250)
  const beforeIdle = await readWebglStats(page)
  expect(beforeIdle.nonBlankFraction).toBeGreaterThan(0.35)
  expect(beforeIdle.uniqueColors).toBeGreaterThan(18)
  await page.waitForTimeout(450)
  const afterIdle = await readWebglStats(page)
  expect(afterIdle.hash).toBe(beforeIdle.hash)

  await page.getByRole('button', { name: 'q density' }).click()
  await expect(page.locator('.webgl-wrap')).toHaveAttribute('data-view-mode', 'density')
  await page.getByRole('button', { name: '3D spins' }).click()
  await expect(page.locator('.webgl-wrap')).toHaveAttribute('data-view-mode', 'spin')

  await page.getByRole('button', { name: 'Local probe' }).click()
  await expect(page.locator('.probe-toggle')).toContainText('Probe active')
  const probeCanvasBox = await page
    .locator('canvas[aria-label="Spin texture canvas"]')
    .first()
    .boundingBox()
  if (!probeCanvasBox) throw new Error('Probe canvas bounding box was not available')
  await page.mouse.click(
    probeCanvasBox.x + probeCanvasBox.width * 0.56,
    probeCanvasBox.y + probeCanvasBox.height * 0.52,
  )
  await expect(page.locator('.stage-probe-card')).toBeVisible()
  await expect(page.locator('.probe-profile')).toBeVisible()
  await page.locator('.probe-toggle').click()
  await page.getByRole('tab', { name: 'Parameters' }).click()

  await page.locator('input[type="range"]').first().evaluate((element) => {
    const setter = Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value')?.set
    setter?.call(element, '0.72')
    element.dispatchEvent(new Event('input', { bubbles: true }))
    element.dispatchEvent(new Event('change', { bubbles: true }))
  })
  await expect(page.locator('.slider-row').filter({ hasText: 'Radius' }).locator('strong')).toHaveText(
    '0.72',
  )
  await page.getByRole('tab', { name: 'Topology' }).click()
  await expect(page.locator('.q-card strong').first()).toContainText('1.000')
  const canvasBox = await page
    .locator('canvas[aria-label="Spin texture canvas"]')
    .first()
    .boundingBox()
  if (!canvasBox) throw new Error('Spin canvas bounding box was not available')
  await page.mouse.move(canvasBox.x + canvasBox.width * 0.45, canvasBox.y + canvasBox.height * 0.45)
  await page.mouse.down()
  await page.mouse.move(canvasBox.x + canvasBox.width * 0.66, canvasBox.y + canvasBox.height * 0.56)
  await page.mouse.up()
  await page.waitForTimeout(150)
  const afterDrag = await readWebglStats(page)
  expect(afterDrag.hash).not.toBe(afterIdle.hash)

  await page.getByRole('tab', { name: 'Parameters' }).click()
  const polarityControl = page.getByRole('group', { name: 'Core polarity p' })
  await polarityControl.getByRole('button').first().click()
  await expect(page.locator('.specimen-status')).toContainText('Q -1.000')
  await polarityControl.getByRole('button').nth(1).click()
  await expect(page.locator('.specimen-status')).toContainText('Q 1.000')

  await Promise.all([
    page.waitForURL(/#\/explore\/antiskyrmion$/),
    page.getByRole('link', { name: /Antiskyrmion opposite winding/ }).click(),
  ])
  await expect(page.locator('h1').first()).toContainText('Antiskyrmion')
  await expect(page.locator('.specimen-status')).toContainText('Q -1.000')

  await Promise.all([
    page.waitForURL(/#\/compare$/),
    page.locator('.topbar-nav').getByRole('link', { name: 'Compare' }).click(),
  ])
  await expect(page.locator('.bar-row')).toHaveCount(2)
  await page.getByRole('button', { name: /Meron/ }).click()
  await expect(page.locator('.bar-row')).toHaveCount(2)
  await expect(page.locator('.compare-slots')).toContainText('Meron')

  await Promise.all([
    page.waitForURL(/#\/methodology$/),
    page.locator('.topbar-nav').getByRole('link', { name: 'Methods' }).click(),
  ])
  await expect(page.locator('h1').first()).toContainText('Spin texture methods')
  await expect(page.locator('.katex').first()).toBeVisible()
  await expect(page.locator('.reference-shelf')).toHaveCount(1)
  await expect(page.locator('.reference-shelf a')).toHaveCount(16)
  await expect(page.locator('.reference-shelf')).toContainText('Rabindra Nepal')
  await expect(page.locator('.reference-shelf')).toContainText('Berg & Lüscher')
  await expect(page.locator('.reference-shelf')).toContainText('Bogdanov & Hubert')
  await expect(page.locator('.convention-board')).not.toContainText('Kovalev')

  expect(messages).toEqual([])
})
