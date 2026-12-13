// Additional important proteins (both cell types) and everything specific to the dopamine-neuron mode:
// DAT, VMAT2, TH/AADC, D2 autoreceptor + GIRK2, pacemaker channels, neuromelanin, unmyelinated axon with
// en-passant dopamine varicosities, and D1/D2 receptors on the striatal target dendrite.
// Placement is illustrative; which proteins belong where follows the literature summarised in data.js.
import * as THREE from 'three';
import { W, V3, TAU, add, put, site, tour, membraneMat, qFromY, mergeRaw, somaSurf, inCone } from './world.js';
import { mito } from './organelles.js';

const perp = (d) => (Math.abs(d.y) < 0.9 ? V3(0, 1, 0) : V3(1, 0, 0)).cross(d).normalize();
export function buildMore(rng) {
  const Q = W.Q, roots = W.somaRoots || [], DA = W.DA;
  const dends = W.neurites.filter(n => n.kind === 'dendrite' && !/downstream/.test(n.label || ''));
  const post = W.neurites.find(n => /downstream/.test(n.label || ''));
  const onSoma = (id, n) => { for (let i = 0; i < n * Q; i++) { const o = somaSurf(rng.dir()); if (roots.some(s => inCone(o.p, s))) continue; put(id, o.p, qFromY(o.n, rng() * TAU)); } };
  const onPath = (id, n, P, s0 = 1, s1 = P.len - .5) => { for (let i = 0; i < n * Q; i++) { const o = P.off(rng.range(Math.max(s0, P.s0 || 0), s1), rng() * TAU, -1); put(id, o.p, qFromY(o.nrm, rng() * TAU)); } };
  const onDend = (id, n) => { const L = dends.reduce((a, d) => a + d.len, 0); for (const d of dends) onPath(id, n * d.len / L, d, 2); };

  // ---- both cell types: more channels, receptors and transporters on soma and dendrites
  for (const [id, ns, nd] of [['bk', 90, 120], ['kir', 110, 150], ['kcc2', 130, 220], ['glyr', 40, 60], ['nachr', 50, 90], ['asic', 50, 110], ['p2x', 40, 80], ['adcy', 70, 160], ['app_secretase', 50, 90], ['d1r', DA ? 0 : 60, DA ? 0 : 200], ['d2r', DA ? 260 : 20, DA ? 520 : 50], ['girk2', DA ? 260 : 50, DA ? 520 : 130]]) { if (ns) onSoma(id, ns); if (nd) onDend(id, nd); }
  // ---- presynaptic vesicle-cycle machinery in every bouton; GAT1 on the inhibitory ones
  for (const b of W.boutons) {
    const n = Math.max(1, Math.round(3 * Q)), ax = (b.axis || V3(0, 1, 0)).clone().normalize(), back = b.c.clone().sub(b.az).normalize();
    for (const id of ['nsf', 'dynamin', 'ap2', 'syt1']) for (let i = 0; i < n; i++) put(id, b.c.clone().add(rng.dir().multiplyScalar(b.r * .7 * Math.cbrt(rng()))), rng.quat());
    for (const id of ['munc13', 'munc18']) for (let i = 0; i < n; i++) put(id, b.az.clone().addScaledVector(back, rng.range(.03, .09)).add(perp(back).applyAxisAngle(back, rng() * TAU).multiplyScalar(rng() * b.r * .35)), rng.quat());
    if (b.kind === 'gaba') for (let i = 0; i < 14 * Q; i++) { const d = rng.dir(); if (d.dot(back) < -.2) continue; put('gat1', b.c.clone().addScaledVector(d, b.r), qFromY(d, rng() * TAU)); }
  }
  // ---- mitochondria: MAO on the outer membrane; uniporter, ADP/ATP carrier and complex II on the inner boundary membrane
  for (const m of W.mitos) {
    const ab = m.b.clone().sub(m.a), L = ab.length(), t = ab.clone().normalize(), u = perp(t), n = Math.max(2, Math.round((4 + L * 5) * Q));
    for (const [id, k, f] of [['maob', 1, 1], ['mcu', .86, .35], ['ant', .86, 1], ['sdh', .86, .6]]) for (let i = 0; i < n * f; i++) {
      const s = rng.range(.15, .85), d = u.clone().applyAxisAngle(t, rng() * TAU); put(id, m.a.clone().addScaledVector(ab, s).addScaledVector(d, m.r * k), qFromY(k < 1 ? d.clone().negate() : d, rng() * TAU));
    }
    for (const id of ['cs', 'sod2']) for (let i = 0; i < Math.max(1, n * .3); i++) put(id, m.a.clone().addScaledVector(ab, rng.range(.2, .8)).add(rng.dir().multiplyScalar(m.r * .5 * rng())), rng.quat());
  }
  if (!DA) return;

  // =============================== dopamine neuron ===============================
  // somatodendritic membrane: DAT, pacemaker channels (Cav1.3 as 'cav1', HCN), K-ATP relatives
  onSoma('dat', 420); onDend('dat', 900); onSoma('cav1', 260); onDend('cav1', 420); onSoma('hcn', 260); onDend('hcn', 300); onSoma('nachr', 120); onSoma('kir', 160);
  { const o = somaSurf(V3(.3, .2, 1).normalize()); 
    tour('Dopamine-neuron membrane', o.p.clone().addScaledVector(o.n, -.5), o.p, 'DAT re-uptake pumps, D2 autoreceptors and the GIRK2 channels they open, plus the Cav1.3 and HCN channels that make this cell fire on its own.'); }
  // somatodendritic dopamine vesicles
  const vesicle = (c) => { put('da_vesicle', c, rng.quat()); for (let k = 0; k < 2; k++) { const d = rng.dir(); put('vmat2', c.clone().addScaledVector(d, .062), qFromY(d, rng() * TAU)); } };
  for (const d of dends) for (let i = 0; i < 5 * d.len * Q; i++) { const s = rng.range(2, d.len - 1), o = d.off(s, rng() * TAU, -1); vesicle(o.p.clone().addScaledVector(o.nrm, -rng.range(.12, .3))); }
  // neuromelanin
  { const dir = V3(-.55, -.35, .75).normalize(); let first = null;
    for (let i = 0, made = 0; i < 400 && made < 46; i++) {
      const c = somaSurf(dir.clone().add(rng.dir().multiplyScalar(.55)).normalize()).p.clone().sub(W.soma.c).multiplyScalar(rng.range(.55, .86)).add(W.soma.c);
      if (c.distanceTo(W.nuc.c) < W.nuc.r + .9) continue; made++; const r = rng.range(.2, .52); put('neuromelanin', c, rng.quat(), V3(r, r * .8, r * .9)); first ||= c;
    }
    const mid = somaSurf(dir).p.clone().sub(W.soma.c).multiplyScalar(.72).add(W.soma.c);
    site('neuromelanin', mid.clone().addScaledVector(dir, -5.5).add(V3(0, 2, 0)), mid, 'Neuromelanin', 14);
    tour('Neuromelanin', mid.clone().addScaledVector(dir, -5.5).add(V3(0, 2, 0)), mid, 'Dark pigment granules made from oxidised dopamine: the reason the substantia nigra is black. Prominent in human neurons, sparse in rodents.'); }
  // Lewy-type inclusion (pathology, for reference)
  { const dir = V3(.6, -.6, -.5).normalize(), c = somaSurf(dir).p.clone().sub(W.soma.c).multiplyScalar(.74).add(W.soma.c);
    for (let i = 0; i < 520 * Q; i++) put('lewy', c.clone().add(rng.dir().multiplyScalar(.45 * Math.cbrt(rng()))), rng.quat(), 1.6);
    site('lewy', c.clone().addScaledVector(dir, -1.6), c, 'α-Synuclein fibrils (pathology)', 7); }
  // unmyelinated axon with en-passant varicosities
  const ax = W.axon.path, AL = W.axon.len, V = []; let k = 0;
  for (let s = 24; s < AL - 4; s += rng.range(3.6, 5.6), k++) {
    const a = ax.at(s), r = rng.range(.85, 1.1), c = a.p.clone(); const g = new THREE.SphereGeometry(r, 28, 20); g.scale(1, 1, 1); g.applyQuaternion(qFromY(a.t)); g.scale(1, 1, 1); g.translate(c.x, c.y, c.z); V.push(g);
    for (let i = 0; i < 150 * Q; i++) { const d = rng.dir(); vesicle(c.clone().addScaledVector(d, r * rng.range(.5, .88))); }
    for (let i = 0; i < 60 * Q; i++) { const d = rng.dir(); if (Math.abs(d.dot(a.t)) > .8) continue; put('dat', c.clone().addScaledVector(d, r), qFromY(d, rng() * TAU)); }
    for (let i = 0; i < 12 * Q; i++) { const d = rng.dir(); if (Math.abs(d.dot(a.t)) > .8) continue; put(rng.pick(['d2r', 'cav2', 'nachr']), c.clone().addScaledVector(d, r), qFromY(d, rng() * TAU)); }
    for (let i = 0; i < 70 * Q; i++) put('dopamine', c.clone().add(rng.dir().multiplyScalar(r * rng.range(1.04, 1.9))), rng.quat(), .011);
    if (k % 2 === 0) mito(ax.off(s + 1.2, k, -.3).p, ax.off(s + 2.6, k + .2, -.3).p, .17, false, rng);
    if (k === 2) { site('da_varicosity', c.clone().addScaledVector(a.n, 4).addScaledVector(a.t, -2), c, 'Dopamine varicosity', 14); site('da_vesicle', c.clone().addScaledVector(a.b, r * .35), c.clone().addScaledVector(a.b, r * .8)); site('vmat2', c.clone().addScaledVector(a.b, r * .45), c.clone().addScaledVector(a.b, r * .8)); site('dopamine', c.clone().addScaledVector(a.n, r + 1.2), c);
      tour('Dopamine varicosity', c.clone().addScaledVector(a.n, 3.2).addScaledVector(a.t, -1.6), c, 'A bead on the thin unmyelinated axon, full of VMAT2-loaded vesicles and ringed with DAT. Dopamine diffuses away from it rather than crossing a tight cleft.'); }
  }
  add(new THREE.Mesh(mergeRaw(V), membraneMat(0x7dd3fc, { opacity: .3 })), 'da_varicosity');
  onPath('dat', 900, ax, 22, AL - 1); onPath('nav', 260, ax, 22, AL - 1); onPath('kv', 160, ax, 22, AL - 1); onPath('nka', 300, ax, 22, AL - 1);
  // the striatal target: D1/D2 receptors, adenylyl cyclase
  if (post) { for (const [id, n] of [['d1r', 520], ['adcy', 260], ['d2r', 90], ['kir', 200]]) onPath(id, n, post, .5, post.len - .5);
    const a = post.at(post.len / 2); site('msn_spine', a.p.clone().addScaledVector(a.n, 6), a.p, 'Striatal spiny projection neuron', 30);
    tour('Striatal target', a.p.clone().addScaledVector(a.n, 5).addScaledVector(a.t, 3), a.p, 'A spiny projection neuron of the striatum. D1 receptors and adenylyl cyclase in its membrane turn passing dopamine into cAMP.'); }
}
