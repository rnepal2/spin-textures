# Time-resolved view of field-driven collapse

This movie follows physical Landau–Lifshitz–Gilbert simulation time, not a minimum-energy path. The underlying calculation uses the same triangular nearest-neighbor Hamiltonian as [the validated E2 protocol](FIELD_GATE.md). A 4 T relaxed skyrmion is stepped to 8 T at t = 0, held at 8 T for 16 ps, then relaxed at 4 T to 26 ps. Temperature and current torque are zero; damping is 0.1. The movie shows the first 2.25 ps, with variable playback speed. Embedded times are exact saved-state labels, not the movie's wall time. The 10 nm main view and atomic inset are cropped around the collapsing core; the calculation uses the whole 96 × 96 periodic lattice.

The atomic inset highlights the triangle whose signed solid-angle contribution crosses a branch cut. The diagnostic distinguishes this from a disappearance caused by a crop or by insufficient images: it requires a global lattice Q jump, a determinant sign change on that triangle, and negative solid-angle denominators on both sides. The outline is a locator for the specific triangle identified from the simulation; it does not mark a singular configuration at every frame. Before and after stills use the actual saved states; there is no spin or Q interpolation across the event.

### Measured event

The denser 96 × 96 replay narrowed the charge jump to **1.670–1.675 ps** at a 0.5 fs integration step. At 1 fs, the recorded bracket was 1.670–1.680 ps. Both runs singled out the same oriented lattice triangle, with vertices in row/column order (48,48), (48,49), (49,48). The finer run's determinant changed from −0.08260 to +0.01651 while its denominator stayed negative (−0.49544 to −0.49982). The global charge went from −1 to 0; maximum spin-norm error was below 2.7 × 10⁻¹³. These are sampled brackets, not interpolated crossing times. [Numerical record](results/field-film-96-window.json).

The film is evidence for the modeled protocol, not for an experimental switching field, a finite-temperature lifetime, or the time along a barrier path.

## Reproduce

Reuse the pinned Spirit build described in [the field gate](FIELD_GATE.md). Install Pillow and make FFmpeg with H.264 and the DejaVu Sans fonts available to render the cinematic assets. Run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 PYTHONPATH=. python research/skyrmion-dynamics/field_film.py /tmp/field-film --size 96 --window-only
ffprobe -v error -show_entries stream=width,height,r_frame_rate /tmp/field-film/Spin-Textures-8T-field-pulse-4K.mp4
```

The exporter writes a dense saved-state archive, JSON diagnostics for both integration timesteps, the 4K film, and before/after stills. Pass `--no-render` for a simulation-only run or `--render-only` to render from existing exported files. The optional `--window-only` flag audits only the movie interval and does not claim a recovery check.
