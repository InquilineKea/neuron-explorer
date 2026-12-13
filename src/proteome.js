// Protein atlas: measured abundance of the catalogue's proteins in mouse brain (PaxDb 5.0 mass spectrometry),
// plus the make-up of the postsynaptic density. Built by tools/build_proteome.py into assets/proteome.json.
import { INFO } from './data.js';
import { W } from './world.js';
const $ = (id) => document.getElementById(id), esc = (s) => String(s).replace(/[&<>]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' }[c]));
let P = null, set = 0, show = null;
// Copies in one average forebrain PSD (~360 nm across, ~1 GDa). Approximate literature values, quoted from memory of
// Sheng & Hoogenraad 2007 (Annu Rev Biochem), Cheng et al. 2006 and Chen et al. 2005 — check before relying on them.
export const PSD = [
  ['camkii', 'CaMKII (α + β subunits)', 5600, 'about 470 twelve-subunit holoenzymes'], ['syngap', 'SynGAP', 360, ''], ['psd95', 'PSD-95', 300, '~400 with PSD-93, SAP102 and SAP97'],
  ['gkap', 'GKAP / SAPAP', 150, ''], ['shank', 'Shank', 150, ''], ['homer', 'Homer', 60, ''], ['ampar', 'AMPA receptor', 60, 'tetramers; varies ~15–100 with synapse strength'], ['nmdar', 'NMDA receptor', 20, 'tetramers'],
];
const LAYERS = [['Cleft', 'lrrtm ephb nrx_nlgn ncad'], ['Membrane', 'ampar tarp nmdar mglur'], ['0–10 nm: membrane-proximal scaffold', 'psd95 syngap densin akap79 kalirin'], ['10–25 nm: linker layer', 'gkap shank irsp53 camkii'],
  ['25–50 nm: deep layer and actin', 'homer cortactin actinin drebrin spinophilin neurogranin'], ['Edge (endocytic zone)', 'pick1 arc_capsid']];
const ppm = (v) => v >= 100 ? v.toFixed(0) : v >= 1 ? v.toFixed(1) : v > 0 ? v.toFixed(2) : '—';
const bar = (id, label, v, extra, cls = '') => `<div class="gb pb ${id && INFO[id] ? '' : 'nc'} ${cls}" data-id="${id || ''}" title="${esc(extra)}"><span>${esc(label)}</span><i><b style="width:${v > 0 ? Math.max(2, Math.min(100, Math.log10(v + 1) / 4.2 * 100)).toFixed(0) : 0}%;background:${id && INFO[id] ? '#' + (INFO[id].col || 0x8fc0ff).toString(16).padStart(6, '0') : '#3d4c70'}"></b></i><em>${ppm(v)}</em></div>`;
export async function initProteome(showInfo) {
  P = await (await fetch('./assets/proteome.json')).json(); show = showInfo;
  const el = $('prot');
  el.innerHTML = `<button id="protClose" title="Close">×</button><div class="cat">Protein atlas · measured abundance</div><h2>Which proteins matter most?</h2>
    <div class="src">Bars show how many copies of each protein were measured per million protein molecules (ppm, log scale). Click a coloured row to fly to that protein in the model.</div>
    <select id="protSet">${P.sets.map((s, i) => `<option value="${i}">${esc(s)}</option>`).join('')}</select>
    <h3>The postsynaptic density <small>copies per PSD · ppm in tissue</small></h3><div id="protPSD"></div>
    <div class="src">Copies per PSD are approximate literature values for an average forebrain synapse (Sheng &amp; Hoogenraad 2007; Cheng et al. 2006), not from the downloaded dataset. In the model the PSD is thinned but keeps this order of layers, and receptors sit in nanodomains facing presynaptic release sites.</div>
    <h3>PSD layers in the model</h3><div id="protLayers"></div>
    <h3>Every protein in this model, ranked</h3><div id="protMine"></div>
    <h3>The 145 most abundant brain proteins <small>grey = not modelled</small></h3><div id="protTop"></div>
    <div class="src">${esc(P.source)} · ${P.n.toLocaleString()} proteins. Whole-tissue values: they mix neurons, glia and blood, and under-count membrane proteins. Each model structure is represented by one gene (e.g. AMPA receptor = Gria1).</div>`;
  $('protClose').onclick = () => { el.hidden = true; };
  $('protSet').onchange = (e) => { set = +e.target.value; draw(); };
  el.addEventListener('click', (e) => { const g = e.target.closest('.pb'); if (g && g.dataset.id && INFO[g.dataset.id]) show(g.dataset.id, true); });
  draw();
}
function draw() {
  const v = (id) => P.ids[id] ? P.ids[id][1 + set] : 0;
  $('protPSD').innerHTML = PSD.map(([id, n, c, note]) => `<div class="gb pb" data-id="${id}" title="${esc(note)}"><span>${esc(n)}</span><i><b style="width:${(Math.log10(c) / 3.8 * 100).toFixed(0)}%;background:#${(INFO[id].col || 0xffffff).toString(16).padStart(6, '0')}"></b></i><em>${c.toLocaleString()} · ${ppm(v(id))}</em></div>`).join('');
  $('protLayers').innerHTML = LAYERS.map(([n, ids]) => `<div class="src"><b>${esc(n)}</b> — ${ids.split(' ').filter(k => INFO[k]).map(k => `<span class="pb lnk gb" data-id="${k}">${esc(INFO[k].n.split(' (')[0])}</span>`).join(', ')}</div>`).join('');
  const mine = Object.keys(P.ids).filter(k => INFO[k] && W.sites[k]).sort((a, b) => v(b) - v(a));
  $('protMine').innerHTML = mine.map(k => bar(k, INFO[k].n.split(' (')[0], v(k), P.ids[k][0] + (v(k) ? '' : ' — not detected in this dataset'))).join('');
  $('protTop').innerHTML = P.top.map(([g, a, ann, id], i) => bar(id && W.sites[id] ? id : '', `${i + 1}. ${g}`, a, ann + (id && INFO[id] ? ' — in the model as ' + INFO[id].n : ''))).join('');
}
export function protCard(id) {
  if (!P || !P.ids[id]) return ''; const [g, b, , , , r] = P.ids[id], l = P.loc[g];
  return `<div class="tx"><b>Protein abundance:</b> ${b ? `${ppm(b)} ppm in mouse brain — rank ${r.toLocaleString()} of ${P.n.toLocaleString()}` : 'not detected in the brain proteome dataset'} <small>(${g}, PaxDb 5.0)</small>${l && /Enhanced|Supported/.test(l[1]) ? `<br><small>Human Protein Atlas location in cultured cells: ${esc(l[0])}</small>` : ''}</div>`;
}
