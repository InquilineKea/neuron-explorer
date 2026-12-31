# Neuron Explorer

An illustrative 3D prototype with a CPU-only animated equivalent-cable viewer at the same landing URL. On unsupported WebGL2 or a rendering failure, the portable viewer opens automatically. Append `?mode=2d` to select it directly, or use `?mode=3d` to try the original 3D scene. The standalone `biophysics.html` exposes the actual solver and downloadable numerical traces.

## Evidence boundary
- The 3D scene uses compressed procedural cell shapes and sampled/illustrative molecular placement. It is **not** a reconstructed neuron or a single measured spatial-omics dataset. Actual source-data layers are independent; particle counts do not measure abundance.
- Portable view solves the same `src/cable.js` equivalent dendrite–soma–axon model (141 compartments, 0.0005 ms integration, 0.05 ms samples). It visualizes time, space, and voltage consistently, but is not calibrated electrophysiology for cortex or substantia nigra.
- Separate pedagogical release animation is restricted to glutamatergic synapses, not driven by the cable simulation. Kinesin 8 nm steps are idealized; dynein return transport no longer pretends to count identical steps or ATP.
- Molecular movement uses Brownian approximations, camera-local particles, periodic visual wrapping and heuristic diffusion parameters. It is not a trajectory dataset.
- Reference: [Hodgkin & Huxley 1952](https://doi.org/10.1113/jphysiol.1952.sp004764), [kinesin stepping](https://pubmed.ncbi.nlm.nih.gov/9237757/), [dynein variable stepping](https://pubmed.ncbi.nlm.nih.gov/16873064/), [experimental spine nanocolumns](https://www.nature.com/articles/nature19058).

## Run
Serve the root with `python -m http.server 8000`. All model modules are local to this site.
