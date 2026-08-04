import type { TextureParams } from '../types'

type ParameterControlsProps = {
  params: TextureParams
  onChange: (params: TextureParams) => void
  onReset: () => void
  stressMode?: boolean
}

type SliderKey = keyof Pick<
  TextureParams,
  | 'radius'
  | 'wallWidth'
  | 'helicity'
  | 'ellipticity'
  | 'displacementX'
  | 'displacementY'
  | 'noise'
  | 'backgroundTilt'
>

const SLIDERS: Array<{
  key: SliderKey
  label: string
  min: number
  max: number
  step: number
  format?: (value: number) => string
}> = [
  { key: 'radius', label: 'Radius', min: 0.18, max: 0.82, step: 0.01 },
  { key: 'wallWidth', label: 'Wall width', min: 0.04, max: 0.34, step: 0.01 },
  {
    key: 'helicity',
    label: 'Helicity',
    min: 0,
    max: Math.PI * 2,
    step: 0.01,
    format: (value) => `${(value / Math.PI).toFixed(2)}π`,
  },
  { key: 'ellipticity', label: 'Ellipticity', min: 0.52, max: 1.82, step: 0.01 },
  { key: 'displacementX', label: 'Core x', min: -0.46, max: 0.46, step: 0.01 },
  { key: 'displacementY', label: 'Core y', min: -0.46, max: 0.46, step: 0.01 },
  { key: 'noise', label: 'Noise', min: 0, max: 0.38, step: 0.01 },
  {
    key: 'backgroundTilt',
    label: 'Background tilt',
    min: -0.72,
    max: 0.72,
    step: 0.01,
    format: (value) => `${Math.round((value * 180) / Math.PI)}°`,
  },
]

function formatDefault(value: number) {
  return value.toFixed(2)
}

export function ParameterControls({
  params,
  onChange,
  onReset,
  stressMode = false,
}: ParameterControlsProps) {
  const update = <K extends keyof TextureParams>(key: K, value: TextureParams[K]) => {
    onChange({ ...params, [key]: value })
  }

  return (
    <div className="control-stack">
      <div className="control-toolbar">
        <div className="segmented-grid">
          <div className="segmented-control">
            <span>Core polarity p</span>
            <div className="segmented" role="group" aria-label="Core polarity p">
              {([-1, 1] as const).map((value) => (
                <button
                  className={params.polarity === value ? 'active' : ''}
                  key={value}
                  type="button"
                  onClick={() => update('polarity', value)}
                >
                  {value > 0 ? '+z' : '-z'}
                </button>
              ))}
            </div>
          </div>
          <div className="segmented-control">
            <span>Vorticity</span>
            <div className="segmented" role="group" aria-label="Vorticity">
              {([-2, -1, 1, 2] as const).map((value) => (
                <button
                  className={params.vorticity === value ? 'active' : ''}
                  key={value}
                  type="button"
                  onClick={() => update('vorticity', value)}
                >
                  {value}
                </button>
              ))}
            </div>
          </div>
        </div>
        <button className="ghost-button compact-reset" type="button" onClick={onReset}>
          Reset
        </button>
      </div>

      <div className={stressMode ? 'slider-grid stress' : 'slider-grid'}>
        {SLIDERS.map((slider) => (
          <label className="slider-row" key={slider.key}>
            <span>
              <span>{slider.label}</span>
              <strong>{(slider.format ?? formatDefault)(params[slider.key])}</strong>
            </span>
            <input
              max={slider.max}
              min={slider.min}
              step={slider.step}
              type="range"
              value={params[slider.key]}
              onChange={(event) => update(slider.key, Number(event.target.value))}
            />
          </label>
        ))}
      </div>
    </div>
  )
}
