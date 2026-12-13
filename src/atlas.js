// Transcriptomics layer: MERFISH cell atlas (Allen Brain Cell Atlas, Zhuang-ABCA-4) + soma-vs-neurite RNA-seq (GEO GSE155540).
// Built by tools/build_atlas.py into assets/atlas.json.
import * as THREE from 'three';
import { W, V3, RNG, TAU, ellipsoid } from './world.js';

// structure id -> gene symbol(s) (mouse/rat)
export const GENE = {
  th: 'Th', aadc: 'Ddc', vmat2: 'Slc18a2', dat: 'Slc6a3', aldh1a1: 'Aldh1a1', d2r: 'Drd2', d1r: 'Drd1', girk2: 'Kcnj6', maob: 'Maob', comt: 'Comt', pka: 'Prkaca', calcineurin: 'Ppp3ca', erk: 'Mapk1', gsk3: 'Gsk3b', cdk5: 'Cdk5', pp2a: 'Ppp2ca', gprotein: 'Gnb1', ras: 'Hras', ampk: 'Prkaa1', pkc: 'Prkcb', arrestin: 'Arrb1', sod1: 'Sod1', catalase: 'Cat', hexokinase: 'Hk1', p97: 'Vcp', gs: 'Glul', gad: 'Gad2', cathepsin_d: 'Ctsd', apoe: 'Apoe', bdnf: 'Bdnf', ache: 'Ache', tdp43: 'Tardbp', parkin: 'Prkn', pink1: 'Pink1', lrrk2: 'Lrrk2', dj1: 'Park7', gba: 'Gba', nsf: 'Nsf', munc18: 'Stxbp1', munc13: 'Unc13a', syt1: 'Syt1', dynamin: 'Dnm1', ap2: 'Ap2a1', adcy: 'Adcy5', nachr: 'Chrna6', glyr: 'Glra1', kcc2: 'Slc12a5', bk: 'Kcnma1', asic: 'Asic1', p2x: 'P2rx4', kir: 'Kcnj2', gat1: 'Slc6a1', app_secretase: 'Psen1', mcu: 'Mcu', ant: 'Slc25a4', sdh: 'Sdha', cs: 'Cs', sod2: 'Sod2', lewy: 'Snca',
  actin_g: 'Actb', actin_f: 'Actb', tubulin: 'Tuba1a', microtubule: 'Tubb3', gapdh: 'Gapdh', enolase: 'Eno2', aldolase: 'Aldoa', pk: 'Pkm', pgk: 'Pgk1', tpi: 'Tpi1', ldh: 'Ldha', ckb: 'Ckb',
  hsp90: 'Hsp90ab1', hsc70: 'Hspa8', tric: 'Cct2', calmodulin: 'Calm1', camkii: 'Camk2a', p1433: 'Ywhaz', ubiquitin: 'Ubb', cofilin: 'Cfl1', profilin: 'Pfn2', eef1a: 'Eef1a1', cypa: 'Ppia',
  uchl1: 'Uchl1', ferritin: 'Fth1', synuclein: 'Snca', arp23: 'Actr2', ankyrin_g: 'Ank3', spectrin: 'Sptbn1', map2: 'Map2', tau: 'Mapt', neurofilament: 'Nefl', kinesin: 'Kif5a', dynein: 'Dync1h1',
  myosin5: 'Myo5a', nka: 'Atp1a3', nav: 'Scn2a', kv: 'Kcna1', kcnq: 'Kcnq2', k2p: 'Kcnk2', cav: 'Cacna1a', ampar: 'Gria1', nmdar: 'Grin1', mglur: 'Grm5', gabaa: 'Gabra1', gabab: 'Gabbr1',
  pmca: 'Atp2b1', ncx: 'Slc8a1', glut3: 'Slc2a3', eaat2: 'Slc1a2', trkb: 'Ntrk2', psd95: 'Dlg4', shank: 'Shank1', homer: 'Homer1', gkap: 'Dlgap1', syngap: 'Syngap1', gephyrin: 'Gphn',
  neuroligin: 'Nlgn1', neurexin: 'Nrxn1', ncadherin: 'Cdh2', synaptophysin: 'Syp', synaptotagmin: 'Syt1', vglut: 'Slc17a7', vgat: 'Slc32a1', snare: 'Snap25', synapsin: 'Syn1', munc18: 'Stxbp1',
  munc13: 'Unc13a', bassoon: 'Bsn', rim: 'Rims1', clathrin: 'Cltc', dynamin: 'Dnm1', vatpase: 'Atp6v1a', serca: 'Atp2a2', ip3r: 'Itpr1', ryr: 'Ryr2', pdi: 'P4hb', calreticulin: 'Calr', bip: 'Hspa5',
  atp_synthase: 'Atp5a1', vdac: 'Vdac1', cytc: 'Cycs', hsp60: 'Hspd1', pdh: 'Pdha1', tom: 'Tomm20', mtorc1: 'Mtor', lamp1: 'Lamp1', importin: 'Kpnb1', pol2: 'Polr2a', topo2: 'Top2b', hnrnp: 'Hnrnpa1',
  aqp4: 'Aqp4', cav1: 'Cacna1c', cav2: 'Cacna1a', hcn: 'Hcn1', kv1: 'Kcna1', kv2: 'Kcnb1', ncad: 'Cdh2', ncam: 'Ncam1', nrx_nlgn: 'Nlgn1', integrin: 'Itgb1', caspr: 'Cntnap1', cohesin: 'Smc1a', gturc: 'Tubg1', tf: 'Creb1',
  ribosome: 'Rpl3', respirasome: 'Ndufs1', gap_junction: 'Gjd2', spliceosome: 'Snrnp200', mitoribosome: 'Mrpl12',
  tmsb4: 'Tmsb4x', crmp2: 'Dpysl2', stathmin: 'Stmn1', mdh: 'Mdh1', pgam: 'Pgam1', prdx: 'Prdx2', eef2: 'Eef2', arf1: 'Arf1', pebp1: 'Pebp1',
  calbindin: 'Calb1', pvalb: 'Pvalb', darpp32: 'Ppp1r1b', chat: 'Chat',
  tarp: 'Cacng2', densin: 'Lrrc7', akap79: 'Akap5', irsp53: 'Baiap2', kalirin: 'Kalrn', cortactin: 'Cttn', drebrin: 'Dbn1', actinin: 'Actn2', spinophilin: 'Ppp1r9b', neurogranin: 'Nrgn', arc_capsid: 'Arc', pick1: 'Pick1', lrrtm: 'Lrrtm2', ephb: 'Ephb2',
  lamin: 'Lmnb1', npc: 'Nup98', mbp: 'Mbp', gfap: 'Gfap', proteasome: 'Psma1', nucleosome: 'H3f3b', arc: 'Arc', bdnf: 'Bdnf',
};
const SHOW = [['Camk2a', '#ffd166'], ['Actb', '#ef476f'], ['Map2', '#06d6a0'], ['Shank1', '#4cc9f0'], ['Dlg4', '#b388ff'], ['Calm1', '#ff9f1c'], ['Tubb3', '#80ed99'], ['Eef1a1', '#f72585'], ['Snap25', '#00b4d8'], ['Gria1', '#c77dff'], ['Arc', '#ffffff'], ['Bdnf', '#ff6b6b']];
const $ = (id) => document.getElementById(id), esc = (s) => String(s).replace(/[&<>]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;' }[c]));
export let A = null, H = null, D = null; let MO = null, rnSel = '0:0'; let dN = +(localStorage.getItem('neDN') || 0); let hN = +(localStorage.getItem('neHN') || 3), hT = localStorage.getItem('neHT') || 'Exc L2-3 LINC00507 FREM3', ghost = null, SC = null, FLY = null;
const SWC_COL = { 1: '#ffffff', 2: '#7d8fb3', 3: '#4cc9f0', 4: '#ff6bd6' }; let typeI = +(localStorage.getItem('neType') || 9), geneSel = null, pts = null, NS = 0, ND = 0, gidx = null;

export async function initAtlas(scene, tex, flyTo) {
  SC = scene; FLY = flyTo;
  [A, H, D] = await Promise.all(['atlas', 'human', 'dopamine'].map(f => fetch(`./assets/${f}.json`).then(r => r.json())));
  try { MO = await fetch('./assets/morph.json').then(r => r.json()); MO.classes = MO.classes.filter(c => c.neurons.length); const i = MO.classes.findIndex(c => c.key === W.CELL); if (i >= 0) rnSel = i + ':0'; } catch (e) { MO = { classes: [], source: '' }; }
  if (!H.neurons[hN]) hN = 0; if (!H.tx.types.some(t => t.name === hT)) hT = H.tx.types[0].name;
  if (!A.merfish.types[typeI]) typeI = 0;
  buildTranscripts(scene, tex); buildPanel(); drawMap(); showType(); colourTranscripts(); showHuman(); showHType(); showDA(); drawDAMap(); showRN();
  if (MO.classes.some(c => c.key === W.CELL)) document.querySelector('#atTabs [data-t=rn]').click();
  if (W.DA) document.querySelector('#atTabs [data-t=da]').click();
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
// a gene drawn from the measured soma (or neurite) transcript abundances
export function randomGene(soma) { if (!pts) return null; const i = soma ? Math.floor(Math.random() * NS) : NS + Math.floor(Math.random() * ND); return pts.userData.names[gidx[i]]; }
export function setTranscriptsVisible(v) { if (pts) pts.visible = v; }

// ---------- panel
function bar(label, v, max, colr, extra = '', gene = label) { return `<div class="gb" data-g="${esc(gene)}"><span>${esc(label)}</span><i><b style="width:${Math.max(2, Math.min(100, v / max * 100)).toFixed(0)}%;background:${colr}"></b></i><em>${extra}</em></div>`; }
function buildPanel() {
  const M = A.merfish, el = $('atlas');
  el.innerHTML = `<button id="atlasClose" title="Close">×</button>
    <div id="atTabs"><button data-t="hs" class="on">Human neuron</button><button data-t="mm">Mouse spatial atlas</button><button data-t="da">Dopamine neuron</button><button data-t="rn">Other real neurons</button></div>
    <div id="tab_hs"><div class="cat">Allen Cell Types Database · human cortex</div><h2>A real human neuron</h2>
    <select id="hsNeuron">${H.neurons.map((n, i) => `<option value="${i}">Layer ${n.layer} ${n.spiny} · ${esc(n.area)} · ${n.name}</option>`).join('')}</select>
    <canvas id="hsMorph" width="640" height="640"></canvas>
    <div class="src"><b style="color:#ff6bd6">■</b> apical dendrite <b style="color:#4cc9f0">■</b> basal dendrite <b style="color:#7d8fb3">■</b> axon — 3D reconstruction of a biocytin-filled cell, pia up.</div>
    <div id="hsInfo"></div>
    <label class="tg"><input id="tGhost" type="checkbox"> Show this reconstruction around the model cell (true proportions)</label>
    <div class="src">${esc(H.source)}. ${H.total} human neurons recorded, ${H.reconstructed} fully reconstructed; ${H.neurons.length} bundled here.</div>
    <h3>Human cortical cell type <small>mean log₂ CPM · vs other neurons</small></h3>
    <select id="hsType">${H.tx.types.map(t => `<option>${esc(t.name)}</option>`).join('')}</select><div id="hsTop"></div>
    <div class="src">${esc(H.tx.source)} · ${H.tx.types.length} neuronal types. Protein info cards show the human expression of their gene in the selected type.</div></div>
    <div id="tab_da" hidden><div class="cat">NeuroMorpho.org · mouse substantia nigra pars compacta</div><h2>A real dopamine neuron</h2>
    <select id="daNeuron">${D.neurons.map((n, i) => `<option value="${i}">${esc(n.name)} · ${esc(n.region)}</option>`).join('')}</select>
    <canvas id="daMorph" width="640" height="640"></canvas>
    <div class="src"><b style="color:#4cc9f0">■</b> dendrites <b style="color:#7d8fb3">■</b> axon (only its first part was traced) — 3D reconstruction, projected flat.</div>
    <div id="daInfo"></div><div class="src">${esc(D.source)}. ${D.neurons.length} cells bundled.${W.DA ? '' : ' Switch “Cell” to Dopamine in the bottom bar to build the model as this cell type.'}</div>
    <h3>Dopamine neurons in a measured brain section</h3><canvas id="daMap" width="600" height="600"></canvas>
    <div class="src">${esc(D.merfish.source)} · section ${esc(D.merfish.section)}. White: the ${D.merfish.nSec} cells of subclass “SNc-VTA-RAmb Foxa1 Dopa” in this section (${D.merfish.nDA} in the whole dataset of ${D.merfish.cells.toLocaleString()} cells).</div>
    <h3>What marks them <small>mean log₂ expr · vs other neurons · % cells</small></h3><div id="daTop">${D.merfish.top.map(([g, mu, d, fr]) => `<div class="gb nc"><span>${esc(g)}</span><i><b style="width:${Math.min(100, mu / 8 * 100).toFixed(0)}%;background:#ffb454"></b></i><em>${mu.toFixed(1)} · +${d.toFixed(1)} · ${(fr * 100).toFixed(0)}%</em></div>`).join('')}</div>
    <h3>Subtypes <small>genes above the dopamine average</small></h3>${D.merfish.types.map(t => `<div class="src"><b>${esc(t.name)}</b> · ${t.n} cells — ${t.top.map(g => `${esc(g[0])} +${g[2].toFixed(1)}`).join(', ')}</div>`).join('')}
    <div class="src">Expression is measured (MERFISH, 1,122-gene panel). The 3D placement of proteins in the model is illustrative.</div></div>
    <div id="tab_rn" hidden><div class="cat">NeuroMorpho.org · reconstructed neurons</div><h2>Real neurons of other classes</h2>
    <select id="rnNeuron">${MO.classes.map((c, i) => `<optgroup label="${esc(c.label)}">${c.neurons.map((n, j) => `<option value="${i}:${j}">${esc(n.name)} · ${esc(n.species)}</option>`).join('')}</optgroup>`).join('')}</select>
    <canvas id="rnMorph" width="640" height="640"></canvas>
    <div class="src"><b style="color:#ff6bd6">■</b> apical dendrite <b style="color:#4cc9f0">■</b> dendrites <b style="color:#7d8fb3">■</b> axon (where traced) — 3D reconstruction, projected flat.</div>
    <div id="rnInfo"></div><div class="src">${esc(MO.source)}. To build the 3D model as one of these classes, use “Cell” in the bottom bar; the model's shape is procedural, guided by these reconstructions.</div></div>
    <div id="tab_mm" hidden><div class="cat">Spatial transcriptomics</div><h2>Which neuron is this?</h2>
    <select id="atType">${M.types.map((t, i) => `<option value="${i}">${esc(t.name)} · ${t.n.toLocaleString()} cells</option>`).join('')}</select>
    <canvas id="atMap" width="600" height="${Math.round(600 * M.aspect)}"></canvas>
    <div class="src">${esc(M.source)} · section ${esc(M.section)} · ${M.cells.toLocaleString()} cells, ${M.neurons.toLocaleString()} neurons, ${M.genes.length} genes. Each dot is one measured cell; the selected type is lit.</div>
    <h3>Marker transcripts of this type <small>mean log₂ expr · vs other neurons</small></h3><div id="atTop"></div>
    <h3>mRNAs enriched in neurites <small>CPM soma → neurite</small></h3><div id="atNeur"></div>
    <h3>mRNAs retained in the soma</h3><div id="atSoma"></div>
    <div class="src">${esc(A.local.source)} · ${A.local.n.toLocaleString()} genes. Click any gene to light up its transcripts in the cell; dot numbers in soma and dendrites follow the measured abundances, exact positions are illustrative.</div>
    <div id="atLegend">${SHOW.map(([g, c]) => `<span class="gb" data-g="${g}"><b style="background:${c}"></b>${g}</span>`).join('')}<span class="gb" data-g=""><b style="background:#8c4866"></b>all other mRNAs</span></div>
    <label class="tg"><input id="tRNA" type="checkbox" ${pts.visible ? 'checked' : ''}> Show transcripts in the cell</label></div>`;
  $('atTabs').onclick = (e) => { const t = e.target.dataset.t; if (!t) return; for (const b of $('atTabs').children) b.classList.toggle('on', b === e.target); for (const k of ['hs', 'mm', 'da', 'rn']) $('tab_' + k).hidden = t !== k; };
  $('rnNeuron').value = rnSel; $('rnNeuron').onchange = (e) => { rnSel = e.target.value; showRN(); };
  $('daNeuron').value = dN; $('daNeuron').onchange = (e) => { dN = +e.target.value; localStorage.setItem('neDN', dN); showDA(); };
  $('hsNeuron').value = hN; $('hsNeuron').onchange = (e) => { hN = +e.target.value; localStorage.setItem('neHN', hN); showHuman(); if (ghost) setGhost(true); };
  $('hsType').value = hT; $('hsType').onchange = (e) => { hT = e.target.value; localStorage.setItem('neHT', hT); showHType(); };
  $('tGhost').onchange = (e) => setGhost(e.target.checked, true);
  $('atType').value = typeI; $('atType').onchange = (e) => { typeI = +e.target.value; localStorage.setItem('neType', typeI); drawMap(); showType(); };
  $('atlasClose').onclick = () => { el.hidden = true; }; $('tRNA').onchange = (e) => { pts.visible = e.target.checked; localStorage.setItem('neRNA', e.target.checked ? '1' : '0'); };
  el.addEventListener('click', (e) => { const g = e.target.closest('.gb'); if (!g || g.classList.contains('nc')) return; selectGene(g.dataset.g || null); });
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
// ---------- human neuron: morphology drawing, electrophysiology, cell-type expression
function drawMorph(n, cv) {
  const x = cv.getContext('2d'), w = cv.width, s = n.swc, N = s.length / 6;
  let x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9; for (let i = 0; i < N; i++) { const X = s[i * 6 + 1], Y = s[i * 6 + 2]; x0 = Math.min(x0, X); x1 = Math.max(x1, X); y0 = Math.min(y0, Y); y1 = Math.max(y1, Y); }
  const k = (w - 30) / Math.max(x1 - x0, y1 - y0), ox = w / 2 - (x0 + x1) / 2 * k, oy = w / 2 + (y0 + y1) / 2 * k;
  x.fillStyle = '#050916'; x.fillRect(0, 0, w, w); x.lineCap = 'round';
  for (const pass of [2, 3, 4]) { x.strokeStyle = SWC_COL[pass]; x.globalAlpha = pass === 2 ? .55 : 1;
    for (let i = 0; i < N; i++) { const o = i * 6, par = s[o + 5]; if (s[o] !== pass || par < 0) continue; x.lineWidth = Math.max(pass === 2 ? .7 : 1.1, s[o + 4] / 10 * 2 * k); x.beginPath(); x.moveTo(ox + s[par * 6 + 1] * k, oy - s[par * 6 + 2] * k); x.lineTo(ox + s[o + 1] * k, oy - s[o + 2] * k); x.stroke(); } }
  x.globalAlpha = 1; x.fillStyle = '#fff'; x.beginPath(); x.arc(ox, oy, Math.max(3, n.somaR * k), 0, 7); x.fill();
  const bar = 100 * k; x.fillRect(16, w - 20, bar, 3); x.font = '18px system-ui'; x.fillText('100 µm', 16, w - 28);
}
function showHuman() {
  const n = H.neurons[hN]; drawMorph(n, $('hsMorph'));
  const P = H.pop[n.spiny === 'aspiny' ? 'aspiny' : 'spiny'], row = (l, v, u, m) => v == null ? '' : `<span>${l}</span><b>${v} ${u}${m ? ` <small>(median ${m[1]})</small>` : ''}</b>`;
  $('hsInfo').innerHTML = `<div class="rg">${row('Donor', `${n.age || '?'}, ${n.sex || '?'}`, n.dx ? '· ' + n.dx + ' surgery' : '')}${row('Region', `${esc(n.area)}, layer ${n.layer}`, n.hemi ? '· ' + n.hemi : '')}
    ${row('Dendrites', (n.dendLen / 1000).toFixed(1), 'mm total · ' + n.stems + ' stems · ' + n.bif + ' branch points')}${row('Reach', n.reach, 'µm from soma')}${row('Soma radius', n.somaR, 'µm')}
    ${row('Resting potential', n.vrest, 'mV', P.vrest)}${row('Input resistance', n.ri, 'MΩ', P.ri)}${row('Membrane τ', n.tau, 'ms', P.tau)}${row('Rheobase', n.rheo, 'pA')}${row('Firing rate', n.rate, 'Hz', P.avg_firing_rate)}
    ${row('f–I slope', n.fi, 'Hz/pA')}${row('Adaptation index', n.adapt, '')}${row('Upstroke/downstroke', n.udr, '', P.upstroke_downstroke_ratio_long_square)}${row('Fast trough', n.trough, 'mV')}</div>
    <div class="src">Medians are over all ${P.n} human ${n.spiny === 'aspiny' ? 'aspiny (inhibitory)' : 'spiny (excitatory)'} neurons in the database.</div>`;
}
function showHType() {
  const t = H.tx.types.find(t => t.name === hT);
  $('hsTop').innerHTML = t.top.map(([g, mu, d]) => `<div class="gb nc"><span>${esc(g)}</span><i><b style="width:${Math.min(100, mu / 14 * 100).toFixed(0)}%;background:${hT.startsWith('Exc') ? '#ff6bd6' : '#4cc9f0'}"></b></i><em>${mu.toFixed(1)} · +${d.toFixed(1)}</em></div>`).join('');
  if (window.__cardRefresh) window.__cardRefresh();
}
// the real reconstruction as a glowing skeleton centred on the model soma (0.25 scene units per µm)
function setGhost(on, fly) {
  if (ghost) { SC.remove(ghost); ghost.geometry.dispose(); ghost = null; } if (!on) return;
  const n = H.neurons[hN], s = n.swc, N = s.length / 6, K = .25, pos = [], col = [], c = new THREE.Color();
  for (let i = 0; i < N; i++) { const o = i * 6, par = s[o + 5]; if (par < 0 || s[o] === 1) continue; c.set(SWC_COL[s[o]] || '#fff'); const m = s[o] === 2 ? .5 : 1.5;
    pos.push(s[par * 6 + 1] * K, s[par * 6 + 2] * K, s[par * 6 + 3] * K, s[o + 1] * K, s[o + 2] * K, s[o + 3] * K); col.push(c.r * m, c.g * m, c.b * m, c.r * m, c.g * m, c.b * m); }
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3)); g.setAttribute('color', new THREE.Float32BufferAttribute(col, 3));
  ghost = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: .9, fog: false, toneMapped: false, depthWrite: false })); ghost.frustumCulled = false; SC.add(ghost);
  if (fly && FLY) FLY(V3(n.reach * K * .9, n.reach * K * .25, n.reach * K * 1.1), V3(0, n.reach * K * .15, 0));
}
export function showGhost() { $('tGhost').checked = true; setGhost(true, false); }
// ---------- extra lines for the info card of a structure
export function cardExtra(id) {
  if (!A) return ''; const g = GENE[id]; if (!g) return '';
  const M = A.merfish, t = M.types[typeI], gi = M.genes.indexOf(g), L = A.local.genes[g]; let h = `<div class="cat">Transcript · <span class="gb lnk" data-g="${g}">${g}</span></div>`;
  if (L) h += `<div class="tx">Soma ${L[0].toFixed(0)} CPM → neurites ${L[1].toFixed(0)} CPM <b style="color:${L[2] > 0 ? '#4cc9f0' : '#ff9f1c'}">(${L[2] > 0 ? '+' : ''}${L[2].toFixed(2)} log₂, ${L[2] > .5 ? 'neurite-enriched' : L[2] < -.5 ? 'soma-retained' : 'both'})</b><br><small>GSE155540, rat hippocampal neurons</small></div>`;
  if (gi >= 0) h += `<div class="tx">MERFISH: ${t.mean[gi].toFixed(2)} in ${esc(t.name)} vs ${M.mean[gi].toFixed(2)} across all neurons (mean log₂)<br><small>Allen Brain Cell Atlas, Zhuang-ABCA-4</small></div>`;
  const hg = H && H.tx.map[g], hi = hg ? H.tx.genes.indexOf(hg) : -1;
  if (hi >= 0) { const ht = H.tx.types.find(t => t.name === hT); h += `<div class="tx">Human cortex: <b>${hg}</b> ${ht.expr[hi].toFixed(1)} in ${esc(hT)} vs ${H.tx.mean[hi].toFixed(1)} across neuronal types (log₂ CPM)<br><small>Allen human cortex SMART-seq</small></div>`; }
  return L || gi >= 0 || hi >= 0 ? h : '';
}

// ---------- dopamine neuron: NeuroMorpho reconstruction + ABCA-2 MERFISH section
function showDA() {
  if (!D.neurons[dN]) dN = 0; const n = D.neurons[dN]; drawMorph(n, $('daMorph'));
  const row = (l, v) => v == null ? '' : `<span>${l}</span><b>${v}</b>`;
  $('daInfo').innerHTML = `<div class="rg">${row('Animal', `${esc(n.species)}${n.strain ? ', ' + esc(n.strain) : ''}, ${esc(n.age || '')} ${esc(n.sex || '')}`)}${row('Region', esc(n.region))}${row('Method', esc(n.method))}
    ${row('Dendrites', (n.dendLen / 1000).toFixed(1) + ' mm total · ' + n.stems + ' stems · ' + n.bif + ' branch points')}${row('Axon traced', (n.axonLen / 1000).toFixed(1) + ' mm')}${row('Reach', n.reach + ' µm from soma')}</div>`;
}
function showRN() {
  const [i, j] = rnSel.split(':').map(Number), c = MO.classes[i], n = c && c.neurons[j]; if (!n) return; drawMorph(n, $('rnMorph'));
  const row = (l, v) => v == null ? '' : `<span>${l}</span><b>${v}</b>`;
  $('rnInfo').innerHTML = `<div class="rg">${row('Class', esc(c.label))}${row('Animal', `${esc(n.species)}${n.strain ? ', ' + esc(n.strain) : ''}, ${esc(n.age || '')} ${esc(n.sex || '')}`)}${row('Region', esc(n.region))}${row('Method', esc(n.method))}
    ${row('Dendrites', (n.dendLen / 1000).toFixed(1) + ' mm total · ' + n.stems + ' stems · ' + n.bif + ' branch points')}${row('Axon traced', n.axonLen ? (n.axonLen / 1000).toFixed(1) + ' mm' : 'not traced')}${row('Reach', n.reach + ' µm from soma')}${row('Archive', esc(n.archive) + (n.ref ? ' · PMID ' + esc(n.ref) : ''))}</div>`;
}
function drawDAMap() {
  const cv = $('daMap'), x = cv.getContext('2d'), m = D.merfish.pts, w = cv.width, h = cv.height;
  x.fillStyle = '#050916'; x.fillRect(0, 0, w, h);
  for (const pass of [0, 1, 2]) { x.fillStyle = ['#1c2742', '#3d5488', '#ffffff'][pass]; const s = pass === 2 ? 3.4 : 1.5;
    for (let i = 0; i < m.length; i += 3) if (m[i + 2] === pass) x.fillRect(m[i] / 1000 * (w - 8) + 4 - s / 2, m[i + 1] / 1000 * (h - 8) + 4 - s / 2, s, s); }
}
