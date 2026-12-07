# Spin Textures figure and motion style

One scientific visual language for the Research page and its article. Dark is the website default; light is a paired export for print or Meromorphy. Neither theme changes the data, ranges, crop coordinates, plotted bounds, or physical time labels.

## Semantic color

- **Signed out-of-plane magnetization:** red at −1, neutral at 0, blue at +1. Always show the signed endpoints. This is not a route or temperature legend.
- **Topological charge density:** teal for negative, neutral at zero, lilac for positive. Its signed scale is separate from magnetization.
- **Route comparison:** interior collapse uses solid orange and edge escape uses dashed teal in the barrier plots. Torque trajectory overlays distinguish the periodic and open controls separately and label both; their path colors do not encode spin sign.
- Canvas, panels, axis text and plot colors come from the [shared two-theme file](../../frontend/src/data/researchTheme.json). Do not reinvent the tokens in animation code or hand-edit figure colors.
- Data labels and plotted strokes must remain legible without hue alone. Keep time, field, distance, Q and units explicit. On phone-sized video crops keep the two readouts large; put detailed methods and caveats in the caption.

## Export

Static charts accept `--theme dark` or `--theme light`. Use SVG for editable charts and 300 dpi PNG for direct insertion. The two lettered atomic spin panels in the barrier comparison are raster layers inside a vector figure. Prefer the original SVG or full-resolution PNG to screen captures when making the article.

The film renderers use the same two themes. Re-render from the stored runs rather than generating a second physical dataset for the light version. The field replay is 3840 × 2160, with actual saved simulation time and Q, plus the same three-spin inset. The variable playback speed does not change the embedded time or interpolate across the charge jump. The current replay is 1920 × 1080 with matched boundary panels and its own physical clock. The equal-scale center path in the Research page never plots an invented core position after winding is lost.

## Reproduce exports

See the input-producing commands in [the barrier report](BARRIER_GATE.md), [the field-replay report](FIELD_FILM.md), [the current report](current_report.md), [the thermal report](thermal_notes.md), and [the defect report](defect_gate.md). For the light files, add `--theme light` to the corresponding plot/render command and write to a separate output directory. To save SVG, name the static plot output `.svg`. Do not substitute a minimum-energy-path coordinate for a physical-time axis.

The short, larger-lattice field replay captures the local transition; the original full-duration recovery check is separately documented. All these values are from the reference model, not measured switching thresholds.
