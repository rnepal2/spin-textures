import { expect, test } from '@playwright/test'

test('research sweep preserves winding with a fixed boundary and loses it at an open edge', async ({
  page,
}) => {
  await page.goto('/')
  await page.getByRole('link', { name: 'Research', exact: true }).click()
  await expect(page.getByRole('heading', {
    name: 'Stability and Dynamics of Magnetic Skyrmions',
  })).toBeVisible()

  const latticeCharge = page.locator('.protection-readouts dd').first()
  const canvas = page.getByLabel('Spin texture canvas')
  await expect(latticeCharge).toHaveText('−1.000')
  const originalField = await canvas.screenshot()
  await page.getByRole('slider', { name: 'Stretch factor' }).press('End')
  await expect(page.getByRole('slider')).toHaveAttribute('aria-valuetext', '1.80×')
  await expect(latticeCharge).toHaveText('−1.000')
  expect((await canvas.screenshot()).equals(originalField)).toBe(false)

  await page.getByRole('button', { name: 'Edge escape' }).click()
  const slider = page.getByRole('slider', { name: 'Core displacement' })
  await expect(latticeCharge).toHaveText('−1.000')
  await slider.fill('26')
  const partialCharge = Number((await latticeCharge.innerText()).replace('−', '-'))
  expect(partialCharge).toBeGreaterThan(-0.9)
  expect(partialCharge).toBeLessThan(-0.1)
  await slider.press('End')
  await expect(latticeCharge).toHaveText('0.000')

  await page.getByRole('button', { name: 'Charge density' }).click()
  await expect(page.locator('.protection-viewer .webgl-wrap')).toHaveAttribute('data-view-mode', 'density')
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(
    await page.evaluate(() => document.documentElement.clientWidth),
  )
})

test('shows the atomistic bracket without calling it a pulse threshold', async ({ page }) => {
  await page.goto('/#/research')
  await page.getByText('Detailed models, convergence checks and additional experiments').click()
  const study = page.getByRole('region', { name: 'What happens as the field rises?' })
  await expect(study.getByText('8.4375 T')).toBeVisible()
  await expect(study.getByText('8.46875 T')).toBeVisible()
  await expect(study.getByText(/not a measured switching field/)).toBeVisible()
  await expect(study.getByText(/erased winding between 1.6 and 1.8 ps/)).toBeVisible()
})

test('shows matched barrier routes without presenting the path as a clock', async ({ page }) => {
  await page.goto('/#/research')
  await page.getByText('Detailed models, convergence checks and additional experiments').click()
  const study = page.getByRole('region', { name: 'Two ways to erase a skyrmion' })
  await expect(study.getByText('Interior collapse', { exact: true })).toBeVisible()
  await expect(study.getByText('Edge escape', { exact: true })).toBeVisible()
  await expect(study.getByText('37.7 meV')).toBeVisible()
  await expect(study.getByText('31.0 meV')).toBeVisible()
  await expect(study.getByRole('img', { name: /not time/ })).toBeVisible()
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(
    await page.evaluate(() => document.documentElement.clientWidth),
  )
})

test('reports the crossover as a barrier ordering rather than a rate', async ({ page }) => {
  await page.goto('/#/research')
  await page.getByText('Detailed models, convergence checks and additional experiments').click()
  const crossover = page.getByRole('region', { name: 'The cheaper route can flip' })
  await expect(crossover.getByText(/4\.55 T.*4\.575 T/)).toBeVisible()
  await expect(crossover.getByRole('img', { name: /not a crossover in rates/ })).toBeVisible()
})

test('switches between bounded heat, torque, defect, and equilibrium results', async ({ page }) => {
  await page.goto('/#/research')
  await page.getByText('Detailed models, convergence checks and additional experiments').click()
  const results = page.getByRole('region', { name: 'What makes a skyrmion survive?' })
  await expect(results.getByText(/censored/)).toBeVisible()
  await results.getByRole('button', { name: 'Spin torque' }).click()
  await expect(results.getByRole('button', { name: 'Spin torque' })).toHaveAttribute('aria-pressed', 'true')
  await expect(results.getByText(/not a calibrated current density|nor a calibrated current density/)).toBeVisible()
  await results.getByRole('button', { name: 'Defects' }).click()
  await expect(results.getByText(/not a depinning barrier/)).toBeVisible()
  await results.getByRole('button', { name: 'Equilibrium' }).click()
  await expect(results.getByText(/not full reproduced phase maps/)).toBeVisible()
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(
    await page.evaluate(() => document.documentElement.clientWidth),
  )
})

test('shares semantic colors, readable field frames, and the measured torque direction', async ({ page }) => {
  await page.goto('/#/research')
  await page.getByText('Detailed models, convergence checks and additional experiments').click()
  const view = page.locator('.research-page')
  const down = await view.evaluate((e) => getComputedStyle(e).getPropertyValue('--research-spin-down').trim())
  expect(down).toBe('#F08A84')
  await expect(view.locator('.research-color-key')).toHaveText('−1+1')
  await page.getByRole('button', { name: 'Charge density' }).click()
  await expect(view.locator('.research-color-key')).toHaveClass(/is-density/)
  const frame = view.getByRole('img', { name: /1\.670 picoseconds/ })
  await frame.scrollIntoViewIfNeeded()
  await expect.poll(() => frame.evaluate((e: HTMLImageElement) => e.naturalWidth)).toBe(1040)
  const results = page.getByRole('region', { name: 'What makes a skyrmion survive?' })
  await results.getByRole('button', { name: 'Spin torque' }).click()
  await expect(results.getByRole('img', { name: /Equal-scale trajectory plot/ })).toBeVisible()
  await expect(results.getByText(/82\.2° from the strip axis/)).toBeVisible()
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(
    await page.evaluate(() => document.documentElement.clientWidth),
  )
})

test('distinguishes gradient drift from uniform heating', async ({ page }) => {
  await page.goto('/#/research')
  await page.getByText('Detailed models, convergence checks and additional experiments').click()
  const panel = page.getByRole('region', { name: 'A temperature gradient can move the swirl' })
  await expect(panel.getByText(/1\.07 nm toward the hotter side/)).toBeVisible()
  await expect(panel.getByRole('img', { name: /Reversing the thermal gradient/ })).toBeVisible()
  await expect(panel.getByText(/not calibrated heat transport/)).toBeVisible()
})

test('the compact summary switches figures and keeps equilibrium separate', async ({ page }) => {
  await page.goto('/#/research')
  const result = page.getByRole('region', { name: 'How strong is topological protection?' })
  await expect(result.getByRole('heading', { name: 'What topology protects', exact: true })).toBeVisible()
  await result.getByRole('button', { name: 'Survival' }).click()
  await expect(result.getByText(/24 of 40 trajectories at 18 ps to 32 of 40 at 36 ps/)).toBeVisible()
  await expect(result.getByRole('button', { name: 'Survival' })).toHaveAttribute('aria-pressed', 'true')
  await result.getByRole('button', { name: 'Motion' }).click()
  await expect(result.getByText(/not electric current density/)).toBeVisible()
  await result.getByRole('button', { name: 'Winding' }).click()
  await result.getByText('Watch interior collapse and edge escape').click()
  await expect(result.locator('video')).toBeVisible()
  const eq = page.getByRole('region', { name: 'Which pattern is preferred at equilibrium?' })
  const img = eq.getByRole('img')
  await img.scrollIntoViewIfNeeded()
  await expect.poll(() => img.evaluate((el: HTMLImageElement) => el.naturalWidth)).toBeGreaterThan(100)
  await eq.getByText('Published diagrams and reproduction scope').click()
  await expect(eq.getByRole('link', { name: 'Pure Rashba (Fig. 3)' })).toBeVisible()
  expect(await page.evaluate(() => document.documentElement.scrollWidth)).toBeLessThanOrEqual(
    await page.evaluate(() => document.documentElement.clientWidth),
  )
})
