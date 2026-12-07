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
