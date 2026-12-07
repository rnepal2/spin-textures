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
  const study = page.getByRole('region', { name: 'What happens as the field rises?' })
  await expect(study.getByText('8.4375 T')).toBeVisible()
  await expect(study.getByText('8.46875 T')).toBeVisible()
  await expect(study.getByText(/not a measured switching field/)).toBeVisible()
  await expect(study.getByText(/erased winding between 1.6 and 1.8 ps/)).toBeVisible()
})

test('shows matched barrier routes without presenting the path as a clock', async ({ page }) => {
  await page.goto('/#/research')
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
