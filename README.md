# Topological Spin Texture Atlas

Interactive static atlas for exploring analytic magnetic spin textures and their topological charge.

**Live site:** [rnepal2.github.io/spin-textures](https://rnepal2.github.io/spin-textures/)

The repository is split into two parts:

- `src/spin_textures`: Python reference implementation for analytic textures and charge calculators.
- `frontend`: React + TypeScript + Vite app for GitHub Pages-friendly visualization.

The frontend keeps route-level composition in `frontend/src/pages`, reusable interface elements in
`frontend/src/components`, numerical models in `frontend/src/sim`, and publication metadata in
`frontend/src/data`.

## Run The Frontend

```bash
cd frontend
npm install
npm run dev -- --host 127.0.0.1
```

The dev server prints the local URL.

## Frontend Checks

```bash
cd frontend
npm run lint
npm run build
npm run test:e2e
```

The end-to-end test verifies the desktop and mobile layouts, WebGL framebuffer output and idle
stability, camera interaction, view switching, local probing, parameter updates, exports, object
routes, two-texture comparison, and the methodology references.

## Python Reference Checks

```bash
PYTHONPATH=src python3 -m unittest discover -s tests
```

You can also inspect a charge from the CLI:

```bash
PYTHONPATH=src python3 -m spin_textures skyrmion --grid 101
```

## Current MVP

- Analytic generators for skyrmion, antiskyrmion, meron, bimeron, skyrmionium, domain wall, and vortex.
- Finite-difference `q(x,y)` density and lattice solid-angle total `Q`.
- Persistent Three.js specimen viewer with dense 3D spin glyphs, fixed camera presets, intentional
  orbit controls, `m_z` surface mode, and a diverging topological-density view.
- Compact live inspector for ansatz parameters, total topology, site-resolved spin/DMI diagnostics,
  horizontal section profiles, model scope, and provenance.
- Convergence, deformation/noise robustness, energy-proxy, emergent-field, and reproducibility
  readouts with JSON/CSV export.
- Unified Explore workspace, two-texture comparison, and equation-first cited Methods route.
- Hash routing and relative Vite asset paths for static hosting.
