// Transcriptomics layer: MERFISH cell atlas (Allen Brain Cell Atlas, Zhuang-ABCA-4) + soma-vs-neurite RNA-seq (GEO GSE155540).
// Built by tools/build_atlas.py into assets/atlas.json.
import * as THREE from 'three';
import { W, V3, RNG, TAU, ellipsoid } from './world.js';

// structure id -> gene symbol(s) (mouse/rat)
export const GENE = {
  actin_g: 'Actb', actin_f: 'Actb', tubulin: 'Tuba1a', microtubule: 'Tubb3', gapdh: 'Gapdh', enolase: 'Eno2', aldolase: 'Aldoa', pk: 'Pkm', pgk: 'Pgk1', tpi: 'Tpi1', ldh: 'Ldha', ckb: 'Ckb',
  hsp90: 'Hsp90ab1', hsc70: 'Hspa8', tric: 'Cct2', calmodulin: 'Calm1', camkii: 'Camk2a', p1433: 'Ywhaz', ubiquitin: 'Ubb', cofilin: 'Cfl1', profilin: 'Pfn2', eef1a: 'Eef1a1', cypa: 'Ppia',
  uchl1: 'Uchl1', ferritin: 'Fth1', synuclein: 'Snca', arp23: 'Actr2', ankyrin_g: 'Ank3', spectrin: 'Sptbn1', map2: 'Map2', tau: 'Mapt', neurofilament: 'Nefl', kinesin: 'Kif5a', dynein: 'Dync1h1',
  myosin5: 'Myo5a', nka: 'Atp1a3', nav: 'Scn2a', kv: 'Kcna1', kcnq: 'Kcnq2', k2p: 'Kcnk2', cav: 'Cacna1a', ampar: 'Gria1', nmdar: 'Grin1', mglur: 'Grm5', gabaa: 'Gabra1', gabab: 'Gabbr1',
  pmca: 'Atp2b1', ncx: 'Slc8a1', glut3: 'Slc2a3', eaat2: 'Slc1a2', trkb: 'Ntrk2', psd95: 'Dlg4', shank: 'Shank1', homer: 'Homer1', gkap: 'Dlgap1', syngap: 'Syngap1', gephyrin: 'Gphn',
  neuroligin: 'Nlgn1', neurexin: 'Nrxn1', ncadherin: 'Cdh2', synaptophysin: 'Syp', synaptotagmin: 'Syt1', vglut: 'Slc17a7', vgat: 'Slc32a1', snare: 'Snap25', synapsin: 'Syn1', munc18: 'Stxbp1',
  munc13: 'Unc13a', bassoon: 'Bsn', rim: 'Rims1', clathrin: 'Cltc', dynamin: 'Dnm1', vatpase: 'Atp6v1a', serca: 'Atp2a2', ip3r: 'Itpr1', ryr: 'Ryr2', pdi: 'P4hb', calreticulin: 'Calr', bip: 'Hspa5',
  atp_synthase: 'Atp5f1a', vdac: 'Vdac1', cytc: 'Cycs', hsp60: 'Hspd1', pdh: 'Pdha1', tom: 'Tomm20', mtorc1: 'Mtor', lamp1: 'Lamp1', importin: 'Kpnb1', pol2: 'Polr2a', topo2: 'Top2b', hnrnp: 'Hnrnpa1',
  lamin: 'Lmnb1', npc: 'Nup98', mbp: 'Mbp', gfap: 'Gfap', proteasome: 'Psma1', nucleosome: 'H3f3b', arc: 'Arc', bdnf: 'Bdnf',
};
const SHOW = [['Camk2a', '#ffd166'], ['Actb', '#ef476f'], ['Map2', '#06d6a0'], ['Shank1', '#4cc9f0'], ['Dlg4', '#b388ff'], ['Calm1', '#ff9f1c'], ['Tubb3', '#80ed99'], ['Eef1a1', '#f72585'], ['Snap25', '#00b4d8'], ['Gria1', '#c77dff'], ['Arc', '#ffffff'], ['Bdnf', '#ff6b6b']];
const $ = (id) => document.getElementById(id), esc = (s) => String(s).replace(/[&<>]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' }[c]));
export let A = null; let typeI = +(localStorage.getItem('neType') || 9), geneSel = null, pts = null, NS = 0, ND = 0, gidx = null;

export async function initAtlas(scene, tex) {
  A = await (await fetch('./assets/atlas.json')).json();
  if (!A.merfish.types[typeI]) typeI = 0;
  buildTranscripts(scene, tex); buildPanel(); drawMap(); showType(); colourTranscripts();
}

// ---------- every dot is one mRNA; gene identity is sampled from measured soma / neurite abundance (positions are illustrative)
function buildTranscripts(scene, tex) {
  const rng = RNG(77), L = A.local, names = Object.keys(L.genes), dend = W.neurites.filter(p => p.kind === 'dendrite');
  NS = Math.round(9000 * W.Q + 3000); ND = Math.round(9000 * W.Q + 3000);
  const pos = new Float32Array((NS + ND) * 3), col = new Float32Array((NS + ND) * 3); gidx = new Int32Array(NS + ND);
  const sampler = (k) => { const cum = new Float64Array(names.length); let s = 0; names.forEach((g, i) => { s += L.genes[g][k]; cum[i] = s; }); return () => { const r = rng() * s; let a = 0, b = names.length - 1; while (a < b) { const m = (a + b) >> 1; if (cum[m] < r) a = m + 1; else b = m; } return a; }; };
  const sS = sampler(0), sD = sampler(1), c = W.soma.c, r = W.soma.r, p = V3();
  for (let i = 0; i < NS; i++) { do { p.set(c.x + (rng() * 2 - 1) * r.x, c.y + (rng() * 2 - 1) * r.y, c.z + (rng() * 2 - 1) * r.z); } while (ellipsoid(p) > .9 || p.distanceTo(W.nuc.c) < W.nuc.r + .15); p.toArray(pos, i * 3); gidx[i] = sS(); }
  const tot = dend.reduce((s, d) => s + d.len, 0);
  for (let i = NS; i < NS + ND; i++) { let x = rng() * tot, d = dend[0]; for (const q of dend) { if (x < q.len) { d = q; break; } x -= q.len; } const o = d.off(Math.min(x, d.len), rng() * TAU, -Math.sqrt(rng()) * .85); o.p.toArray(pos, i * 3); gidx[i] = sD(); }
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setAttribute('color', new THREE.BufferAttribute(col, 3));
  pts = new THREE.Points(g, new THREE.PointsMaterial({ size: .16, map: tex, alphaTest: .3, vertexColors: true, transparent: true, depthWrite: false, toneMapped: false }));
  pts.frustumCulled = false; pts.userData.names = names; pts.visible = localStorage.getItem('neRNA') !== '0'; scene.add(pts);
}
function colourTranscripts() {
  const names = pts.userData.names, col = pts.geometry.attributes.color, pos = pts.geometry.attributes.position, hi = new Map(SHOW.map(([g, c]) => [g, new THREE.Color(c)])), k = new THREE.Color();
  if (geneSel && A.local.genes[geneSel]) { // single-gene view: dot counts in soma vs dendrites follow the measured CPM
    const [so, pr] = A.local.genes[geneSel], mx = Math.max(so, pr, 1e-6), ns = Math.round(NS * so / mx), nd = Math.round(ND * pr / mx);
    for (let i = 0; i < NS + ND; i++) { const on = i < NS ? i < ns : i - NS < nd; k.set(on ? '#ffe066' : '#000000'); col.setXYZ(i, k.r * 1.6, k.g * 1.6, k.b * 1.6); }
    pts.material.alphaTest = .3; pts.material.blending = THREE.AdditiveBlending;
  } else {
    for (let i = 0; i < NS + ND; i++) { const h = hi.get(names[gidx[i]]); if (h) col.setXYZ(i, h.r * 1.5, h.g * 1.5, h.b * 1.5); else col.setXYZ(i, .55, .28, .4); }
    pts.material.blending = THREE.NormalBlending;
  }
  pts.material.needsUpdate = true; col.needsUpdate = true; void pos;
}
export function setTranscriptsVisible(v) { if (pts) pts.visible = v; }

// ---------- panel
function bar(label, v, max, colr, extra = '', gene = label) { return `<div class="gb" data-g="${esc(gene)}"><span>${esc(label)}</span><i><b style="width:${Math.max(2, Math.min(100, v / max * 100)).toFixed(0)}%;background:${colr}"></b></i><em>${extra}</em></div>`; }
function buildPanel() {
  const M = A.merfish, el = $('atlas');
  el.innerHTML = `<button id="atlasClose" title="Close">×</button><div class="cat">Spatial transcriptomics</div><h2>Which neuron is this?</h2>
    <select id="atType">${M.types.map((t, i) => `<option value="${i}">${esc(t.name)} · ${t.n.toLocaleString()} cells</option>`).join('')}</select>
    <canvas id="atMap" width="600" height="${Math.round(600 * M.aspect)}"></canvas>
    <div class="src">${esc(M.source)} · section ${esc(M.section)} · ${M.cells.toLocaleString()} cells, ${M.neurons.toLocaleString()} neurons, ${M.genes.length} genes. Each dot is one measured cell; the selected type is lit.</div>
    <h3>Marker transcripts of this type <small>mean log₂ expr · vs other neurons</small></h3><div id="atTop"></div>
    <h3>mRNAs enriched in neurites <small>CPM soma → neurite</small></h3><div id="atNeur"></div>
    <h3>mRNAs retained in the soma</h3><div id="atSoma"></div>
    <div class="src">${esc(A.local.source)} · ${A.local.n.toLocaleString()} genes. Click any gene to light up its transcripts in the cell; dot numbers in soma and dendrites follow the measured abundances, exact positions are illustrative.</div>
    <div id="atLegend">${SHOW.map(([g, c]) => `<span class="gb" data-g="${g}"><b style="background:${c}"></b>${g}</span>`).join('')}<span class="gb" data-g=""><b style="background:#8c4866"></b>all other mRNAs</span></div>
    <label class="tg"><input id="tRNA" type="checkbox" ${pts.visible ? 'checked' : ''}> Show transcripts in the cell</label>`;
  $('atType').value = typeI; $('atType').onchange = (e) => { typeI = +e.target.value; localStorage.setItem('neType', typeI); drawMap(); showType(); };
  $('atlasClose').onclick = () => { el.hidden = true; }; $('tRNA').onchange = (e) => { pts.visible = e.target.checked; localStorage.setItem('neRNA', e.target.checked ? '1' : '0'); };
  el.addEventListener('click', (e) => { const g = e.target.closest('.gb'); if (!g) return; selectGene(g.dataset.g || null); });
  const L = A.local, f = (g) => { const [so, pr, l] = L.genes[g]; return bar(g, Math.abs(l), 4, l > 0 ? '#4cc9f0' : '#ff9f1c', `${so.toFixed(0)} → ${pr.toFixed(0)}`); };
  $('atNeur').innerHTML = L.neurite.slice(0, 14).map(f).join(''); $('atSoma').innerHTML = L.soma.slice(0, 10).map(f).join('');
}
export function selectGene(g) {
  geneSel = geneSel === g ? null : g; if (geneSel && !A.local.genes[geneSel]) geneSel = null;
  colourTranscripts(); if (geneSel) { pts.visible = true; if ($('tRNA')) $('tRNA').checked = true; }
  for (const b of document.querySelectorAll('.gb')) b.classList.toggle('sel', !!geneSel && b.dataset.g === geneSel);
  const n = $('atNote'); if (n) n.textContent = geneSel ? `${geneSel} mRNA lit` : '';
}
function showType() {
  const M = A.merfish, t = M.types[typeI];
  $('atTop').innerHTML = `<div class="src"><b style="color:${t.col}">●</b> ${esc(t.name)} — class ${esc(t.cls)}, transmitter ${esc(t.nt)}</div>` + t.top.map(([gi, mu, d, fr]) => bar(M.genes[gi], mu, 8, t.col, `${mu.toFixed(1)} · +${d.toFixed(1)} · ${(fr * 100).toFixed(0)}% cells`)).join('');
  if (window.__cardRefresh) window.__cardRefresh();
}
function drawMap() {
  const cv = $('atMap'), x = cv.getContext('2d'), M = A.merfish, m = M.map, w = cv.width, h = cv.height;
  x.fillStyle = '#050916'; x.fillRect(0, 0, w, h);
  for (const pass of [0, 1, 2]) for (let i = 0; i < m.length; i += 3) {
    const t = m[i + 2], sel = t === typeI, kind = sel ? 2 : t < 254 ? 1 : 0; if (kind !== pass) continue;
    x.fillStyle = sel ? '#fff' : t === 255 ? '#1c2742' : t === 254 ? '#33456f' : M.types[t].col; x.globalAlpha = sel ? 1 : pass ? .55 : .8;
    const s = sel ? 3 : 1.6; x.fillRect(m[i] / 1000 * (w - 8) + 4 - s / 2, m[i + 1] / 1000 * (h - 8) + 4 - s / 2, s, s);
  }
  x.globalAlpha = 1;
}
// ---------- extra lines for the info card of a structure
export function cardExtra(id) {
  if (!A) return ''; const g = GENE[id]; if (!g) return '';
  const M = A.merfish, t = M.types[typeI], gi = M.genes.indexOf(g), L = A.local.genes[g]; let h = `<div class="cat">Transcript · <span class="gb lnk" data-g="${g}">${g}</span></div>`;
  if (L) h += `<div class="tx">Soma ${L[0].toFixed(0)} CPM → neurites ${L[1].toFixed(0)} CPM <b style="color:${L[2] > 0 ? '#4cc9f0' : '#ff9f1c'}">(${L[2] > 0 ? '+' : ''}${L[2].toFixed(2)} log₂, ${L[2] > .5 ? 'neurite-enriched' : L[2] < -.5 ? 'soma-retained' : 'both'})</b><br><small>GSE155540, rat hippocampal neurons</small></div>`;
  if (gi >= 0) h += `<div class="tx">MERFISH: ${t.mean[gi].toFixed(2)} in ${esc(t.name)} vs ${M.mean[gi].toFixed(2)} across all neurons (mean log₂)<br><small>Allen Brain Cell Atlas, Zhuang-ABCA-4</small></div>`;
  return L || gi >= 0 ? h : '';
}
