// Rheology of the neuron: how thick, crowded and stiff each compartment is, and how fast things diffuse in it.
// Values are approximate figures from the biophysics literature (source noted per entry); they drive the
// Brownian jitter of the molecular crowd, the drag on the microbot and the diffusion estimates in the info cards.
export const RHEO = {
  ecs: { name: 'Extracellular space', eta: 1.0, gfp: 34, stiff: '0.5–2 kPa (grey matter, shear)', mesh: '20–60 nm wide clefts', crowd: 'volume fraction α ≈ 0.2, tortuosity λ ≈ 1.6', bot: 1, motion: 1.3,
    note: 'Diffusion is slowed ~2.6× (λ²) by the maze of membranes, not by viscosity.', src: 'Syková & Nicholson 2008; Budday 2017' },
  soma: { name: 'Soma cytoplasm', eta: 1.3, gfp: 25, stiff: '0.2–1 kPa (AFM on neuronal somata)', mesh: '~50 nm cytoskeletal mesh', crowd: '200–300 mg/ml protein, 20–30% of volume', bot: .8, motion: 1,
    note: 'Water-like for small solutes, ~3× thicker for a protein, a gel for anything bigger than the mesh.', src: 'Luby-Phelps 2000; Swaminathan 1997; Lu 2006' },
  nucleus: { name: 'Nucleoplasm', eta: 1.4, gfp: 22, stiff: '1–5 kPa (several× the cytoplasm)', mesh: 'chromatin pores ~40–100 nm', crowd: '100–400 mg/ml, chromatin 10–40% of volume', bot: .7, motion: .85,
    note: 'Proteins roam between chromatin domains; the chromatin itself behaves as a soft elastic solid.', src: 'Seksek 1997; Pajerowski 2007' },
  nucleolus: { name: 'Nucleolus', eta: 30, gfp: 1, stiff: 'liquid: viscosity ~10²–10³ Pa·s', mesh: 'condensate, no fixed mesh', crowd: '≥ 200 mg/ml RNA + protein', bot: .35, motion: .15,
    note: 'A phase-separated droplet as viscous as honey to peanut butter; two nucleoli fuse over minutes.', src: 'Brangwynne 2011 (Xenopus oocyte)' },
  mito: { name: 'Mitochondrial matrix', eta: 1.6, gfp: 23, stiff: '—', mesh: 'cristae 20–30 nm apart', crowd: 'up to ~500 mg/ml protein', bot: .7, motion: .8,
    note: 'The most protein-dense aqueous compartment, yet GFP still diffuses only ~3–4× slower than in water.', src: 'Partikian 1998' },
  spine: { name: 'Dendritic spine', eta: 1.5, gfp: 20, stiff: 'actin gel ~1–5 kPa; turns over in ~40 s', mesh: 'branched actin, 30–50 nm', crowd: 'PSD: a ~1 GDa protein condensate', bot: .75, motion: .8,
    note: 'The neck is a diffusion bottleneck: a protein takes ~0.1–1 s to escape the head.', src: 'Star 2002; Bloodgood & Sabatini 2005' },
  bouton: { name: 'Presynaptic bouton', eta: 1.6, gfp: 15, stiff: '—', mesh: 'vesicle cluster, ~10 nm gaps', crowd: 'synapsin–vesicle condensate', bot: .7, motion: .6,
    note: 'Vesicles are held in a liquid-like synapsin phase; a free vesicle moves at only ~0.005 µm²/s.', src: 'Milovanovic 2018; Jordan 2005' },
  cleft: { name: 'Synaptic cleft', eta: 1.9, gfp: null, stiff: '—', mesh: '20 nm wide, bridged by adhesion proteins', crowd: 'dense glycoprotein matrix', bot: .9, motion: 1.1,
    note: 'Glutamate diffuses at ~330 µm²/s here vs ~760 in free solution — it clears the cleft in ~1 ms.', src: 'Nielsen 2004' },
  dend: { name: 'Dendrite / axon cytoplasm', eta: 1.4, gfp: 20, stiff: 'neurites 0.1–0.5 kPa; axons under ~1 nN tension', mesh: 'microtubule bundles 20–60 nm apart', crowd: 'axoplasm: aligned filaments', bot: .8, motion: .9,
    note: 'Along the axis things move freely; sideways the filament bundles get in the way. Motors, not diffusion, do the long hauls.', src: 'Popov & Poo 1992; Dennerll 1989' },
};
RHEO.oligo = RHEO.ecs;
export function rheoFor(loc) { return RHEO[loc.key] || (loc.crowd ? RHEO.dend : RHEO.ecs); }
// Stokes–Einstein in water at 37 °C, then a size-dependent slowdown: small solutes feel ~1.3× water,
// GFP (r ≈ 2.4 nm) ~3×, ribosome-sized particles ~20× (crowding + cytoskeletal sieving).
export function diffusion(rNm, R) {
  const dw = 329 / rNm, rel = (R.eta / 1.3) * (1.3 + 2 * Math.pow(rNm / 2.4, 1.3)), d = dw / rel;
  return { dw, d, rel, t1: 1 / (6 * d) };
}
const fmt = (x) => x >= 100 ? x.toFixed(0) : x >= 10 ? x.toFixed(0) : x >= 1 ? x.toFixed(1) : x >= .01 ? x.toFixed(2) : x.toExponential(1);
const tfmt = (s) => s < 1e-3 ? (s * 1e6).toFixed(0) + ' µs' : s < 1 ? (s * 1e3).toFixed(s < .01 ? 1 : 0) + ' ms' : s.toFixed(1) + ' s';
export function rheoCard(rNm, cat, R) {
  if (!rNm || rNm > 60) return '';
  if (/Channels|Postsynaptic|Presynaptic/.test(cat) && rNm < 12) return `<div class="tx"><b>Mobility</b> — membrane proteins skate in a bilayer ~100× more viscous than water: ~0.1–0.5 µm²/s when free, &lt;0.01 µm²/s once trapped in a synaptic scaffold.<br><small>Estimate; Choquet & Triller 2013</small></div>`;
  const x = diffusion(rNm, R);
  return `<div class="tx"><b>Diffusion in ${R.name.toLowerCase()}</b>: ~${fmt(x.d)} µm²/s (water: ${fmt(x.dw)}), i.e. ${fmt(x.rel)}× slowed — it wanders 1 µm in ~${tfmt(x.t1)}.<br><small>Heuristic Stokes–Einstein estimate for a ${rNm.toFixed(1)} nm particle with size-dependent crowding</small></div>`;
}
export function rheoPanel(el, R, speedK) {
  el.innerHTML = `<div class="cat">Illustrative rheology · ${R.name}</div>
    <div class="rg"><span>Assumed viscosity ratio</span><b>${R.eta >= 10 ? '≫' : '~'}${R.eta.toFixed(1)}× water</b><span>Literature-scale GFP reference</span><b>${R.gfp ? '~' + R.gfp + ' µm²/s' : '—'} <small>(87 in water)</small></b>
    <span>Stiffness</span><b>${R.stiff}</b><span>Mesh</span><b>${R.mesh}</b><span>Crowding</span><b>${R.crowd}</b><span>Microbot drag</span><b>speed ×${speedK.toFixed(2)}</b></div>
    <div class="src">${R.note} <i>${R.src}. Approximate literature context; not a measured parameter fit.</i></div>`;
}
