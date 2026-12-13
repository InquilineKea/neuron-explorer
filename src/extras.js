// Specialised structures around and inside the neuron: perineuronal net, neurovascular unit, microglia,
// electrical synapse, chandelier cartridge, cisternal organelle, nuclear bodies, RNA granules, Golgi outposts,
// ER–plasma-membrane junctions and HCN channels.
import * as THREE from 'three';
import { W, V3, TAU, Path, add, put, site, tour, solid, soft, qFromY, mergeRaw, somaSurf, clamp, smooth, matFor } from './world.js';
import { PGEO } from './proteins.js';

const YA = V3(0, 1, 0);
const perp = (d) => (Math.abs(d.y) < 0.9 ? V3(0, 1, 0) : V3(1, 0, 0)).cross(d).normalize();
const segD = (p, a, b) => { const ab = b.clone().sub(a), t = clamp(p.clone().sub(a).dot(ab) / ab.lengthSq(), 0, 1); return p.distanceTo(a.clone().addScaledVector(ab, t)); };
function cyl(a, b, r, seg = 6) { const d = b.clone().sub(a), g = new THREE.CylinderGeometry(r, r, d.length(), seg, 1, true); g.applyQuaternion(new THREE.Quaternion().setFromUnitVectors(YA, d.clone().normalize())); const m = a.clone().add(b).multiplyScalar(.5); g.translate(m.x, m.y, m.z); return g; }
function ball(c, r, sx = 1, sy = 1, sz = 1, q = null, w = 14, h = 10) { const g = new THREE.SphereGeometry(r, w, h); g.scale(sx, sy, sz); if (q) g.applyQuaternion(q); g.translate(c.x, c.y, c.z); return g; }
function disc(c, n, r, h, seg = 24) { const g = new THREE.CylinderGeometry(r, r, h, seg, 1, false); g.applyQuaternion(new THREE.Quaternion().setFromUnitVectors(YA, n)); g.translate(c.x, c.y, c.z); return g; }
function wander(start, dir, len, rng, step, jit) { const pts = [start.clone()], d = dir.clone().normalize(), p = start.clone(); for (let s = 0; s < len; s += step) { d.add(rng.dir().multiplyScalar(jit)).normalize(); p.addScaledVector(d, step); pts.push(p.clone()); } return pts; }
const mesh = (list, mat, id) => add(new THREE.Mesh(mergeRaw(list), mat), id);

export const extras = { rbc: null };
export function buildExtras(rng) {
  const Q = W.Q, dends = W.neurites.filter(p => p.kind === 'dendrite'), ax = W.axon.path;
  const samples = []; for (const P of W.neurites) for (let i = 0; i < P.S.length; i += 3) samples.push(P.S[i].p);
  const nearRoot = (p, r) => W.somaRoots.some(s => segD(p, s.a, s.b) < r), nearBouton = (p, r) => W.boutons.some(b => b.az.distanceTo(p) < r);

  // ---------- perineuronal net: a lattice of extracellular matrix on the soma with a hole at every synapse
  {
    const N = Math.round(300 + 260 * Q), pts = [], G = [];
    for (let i = 0; i < N; i++) { const y = 1 - 2 * (i + .5) / N, r = Math.sqrt(1 - y * y), a = i * 2.39996 + rng.range(-.25, .25); const o = somaSurf(V3(r * Math.cos(a), y, r * Math.sin(a))); const p = o.p.clone().addScaledVector(o.n, .3); if (!nearRoot(o.p, 2.6) && !nearBouton(o.p, 2.3)) pts.push({ p, n: o.n }); }
    const seen = new Set();
    pts.forEach((a, i) => {
      const nb = pts.map((b, j) => [a.p.distanceToSquared(b.p), j]).filter(x => x[1] !== i).sort((x, y) => x[0] - y[0]).slice(0, 3);
      for (const [d2, j] of nb) { const k = Math.min(i, j) + '_' + Math.max(i, j); if (seen.has(k) || d2 > 9) continue; seen.add(k); const b = pts[j], m = a.p.clone().add(b.p).multiplyScalar(.5).addScaledVector(a.n, .12 + rng.range(-.05, .05)); G.push(new Path([a.p, m, b.p], .5).tube(5, 0, undefined, () => .045)); }
      G.push(ball(a.p, .11, 1, 1, 1, null, 8, 6));
      for (let k = 0; k < 3; k++) { const d = rng.dir(); G.push(cyl(a.p, a.p.clone().addScaledVector(d, .28), .018, 4)); } // aggrecan bottle-brush bristles
    });
    mesh(G, solid(0xe9d8a6, { roughness: .85 }), 'pnn');
    const o = pts[Math.floor(pts.length * .42)]; site('pnn', o.p.clone().addScaledVector(o.n, 4.5), o.p, 'Perineuronal net', 22);
    tour('Perineuronal net', o.p.clone().addScaledVector(o.n, 3).addScaledVector(perp(o.n), 2), o.p, 'A lattice of hyaluronan, aggrecan and tenascin-R wraps the soma, leaving holes where synapses land. It stabilises mature synapses.');
  }

  // ---------- neurovascular unit: capillary, red blood cells, pericyte, astrocyte with end-feet
  {
    let best = null;
    for (let i = 0; i < 400; i++) {
      const dir = rng.dir(), c = dir.clone().multiplyScalar(rng.range(30, 42)), t = perp(dir).applyAxisAngle(dir, rng() * TAU), a = c.clone().addScaledVector(t, -34), b = c.clone().addScaledVector(t, 34);
      let md = 1e9; for (const p of samples) { const d = segD(p, a, b); if (d < md) { md = d; if (best && md < best.md) break; } }
      if (!best || md > best.md) best = { md, c, t, dir };
    }
    const { c, t, dir } = best, R = 4.6, side = dir.clone().cross(t).normalize();
    const pts = []; for (let u = -34; u <= 34; u += 6.8) pts.push(c.clone().addScaledVector(t, u).addScaledVector(side, 2.2 * Math.sin(u * .08)).addScaledVector(dir, 1.5 * Math.cos(u * .06)));
    const V = new Path(pts, .8); V.setRadius(() => R);
    add(new THREE.Mesh(V.tube(28, 0, undefined, () => R), soft(0xff8787, .3, { roughness: .35 })), 'capillary');
    add(new THREE.Mesh(V.tube(28, 0, undefined, () => R + .22), soft(0xffd8a8, .12)), 'basement_membrane');
    const EN = []; for (let s = 6; s < V.len; s += 15) { const o = V.off(s, rng() * TAU, R - .25); EN.push(ball(o.p, 1.5, 1.5, .28, .8, new THREE.Quaternion().setFromUnitVectors(YA, o.nrm))); } // endothelial nuclei bulge into the lumen
    mesh(EN, soft(0xc92a2a, .55, { depthWrite: true }), 'endothelium');
    // red blood cells flow single-file
    const n = 13, rm = new THREE.InstancedMesh(PGEO.rbc, matFor('rbc'), n); rm.frustumCulled = false; add(rm, 'rbc'); W.stats.molecules += n;
    extras.rbc = { mesh: rm, V, n, ph: Array.from({ length: n }, (_, i) => [i / n * V.len + rng.range(-.8, .8), rng() * TAU, rng.range(-.25, .25), rng.range(-.25, .25)]) };
    // pericyte hugging the wall
    { const s0 = V.len * .62, o = V.off(s0, 1.1, R + .35), PG = [ball(o.p, 1.7, 1.5, .55, 1, new THREE.Quaternion().setFromUnitVectors(YA, o.nrm), 18, 12)];
      for (const [da, ds] of [[.9, 9], [-.8, 8], [.5, -9], [-1.0, -7], [1.9, 3], [-1.8, -3]]) { const p = []; for (let k = 0; k <= 5; k++) p.push(V.off(s0 + ds * k / 5, 1.1 + da * k / 5, R + .3).p); PG.push(new Path(p, .5).tube(6, 0, undefined, (s) => .42 * (1 - .65 * s / (Math.abs(ds) + 1)))); }
      mesh(PG, soft(0xf783ac, .8, { depthWrite: true }), 'pericyte'); site('pericyte', o.p.clone().addScaledVector(o.nrm, 7), o.p, 'Pericyte', 30); }
    // astrocyte: soma, bushy processes, two end-feet on the vessel
    { const ac = V.at(V.len * .36).p.clone().addScaledVector(dir, -(R + 7.5)).addScaledVector(side, 3), AG = [ball(ac, 2.5, 1, 1.1, .95, null, 24, 16)], EF = [];
      for (const fs of [.26, .44]) { const o = V.off(V.len * fs, Math.atan2(ac.clone().sub(V.at(V.len * fs).p).dot(V.at(V.len * fs).b), ac.clone().sub(V.at(V.len * fs).p).dot(V.at(V.len * fs).n)), R + .5);
        AG.push(new Path([ac, ac.clone().lerp(o.p, .5).add(rng.dir().multiplyScalar(.8)), o.p], .4).tube(8, 0, undefined, (s) => .35 + .5 * Math.exp(-s / 1.5)));
        EF.push(ball(o.p, 3.1, 1, .16, 1.25, new THREE.Quaternion().setFromUnitVectors(YA, o.nrm), 22, 12));
        for (let k = 0; k < 110 * Q; k++) { const a = rng() * TAU, rr = 2.4 * Math.sqrt(rng()), q = V.off(V.len * fs + rr * Math.cos(a), Math.atan2(o.nrm.dot(V.at(V.len * fs).b), o.nrm.dot(V.at(V.len * fs).n)) + rr * Math.sin(a) / (R + .3), R + .3); put('aqp4', q.p, qFromY(q.nrm.clone().negate(), rng() * TAU)); }
        if (!W.sites.endfoot) { site('endfoot', o.p.clone().addScaledVector(o.nrm, 4).addScaledVector(t, 3), o.p, 'Astrocyte end-foot', 26); site('aqp4', o.p.clone().addScaledVector(o.nrm, -.25).addScaledVector(t, .5), o.p.clone().addScaledVector(o.nrm, -.5)); } }
      for (let k = 0; k < 9; k++) { const d = rng.dir(); if (d.dot(dir) > .5) continue; const w = wander(ac.clone().addScaledVector(d, 2), d, rng.range(7, 13), rng, 1.6, .45), P = new Path(w, .5); AG.push(P.tube(6, 0, undefined, (s) => .09 + .4 * Math.exp(-s / 2.5)));
        for (let j = 0; j < 3; j++) { const a = P.at(rng.range(2, P.len)), w2 = wander(a.p, rng.dir(), rng.range(2, 5), rng, 1, .6); AG.push(new Path(w2, .4).tube(5, 0, undefined, (s) => .06 + .12 * Math.exp(-s))); } }
      mesh(AG, soft(0x51cf66, .5, { depthWrite: true }), 'astrocyte'); mesh(EF, soft(0x8ce99a, .45), 'endfoot');
      site('astrocyte', ac.clone().addScaledVector(dir, -9).addScaledVector(side, 4), ac, 'Astrocyte', 40); }
    const vm = V.at(V.len / 2);
    site('capillary', vm.p.clone().addScaledVector(dir, -15).addScaledVector(side, 9), vm.p, 'Capillary', 60); site('rbc', vm.p.clone().addScaledVector(t, -6), vm.p.clone().addScaledVector(t, 4)); site('endothelium', vm.p.clone().addScaledVector(side, 1), V.at(V.len / 2 + 8).p); site('basement_membrane', vm.p.clone().addScaledVector(dir, -8), vm.p);
    tour('Blood–brain barrier', vm.p.clone().addScaledVector(dir, -17).addScaledVector(side, 11).addScaledVector(t, -8), vm.p, 'A capillary no neuron is more than ~20 µm from: red cells squeeze through single-file, a pericyte grips the wall and astrocyte end-feet studded with aquaporin-4 tile the outside.');
    tour('Inside a capillary', vm.p.clone().addScaledVector(t, -9).addScaledVector(side, 1.2), vm.p.clone().addScaledVector(t, 4), 'Red blood cells deform to pass. Oxygen leaves them here; glucose crosses the endothelium on GLUT1.');
  }

  // ---------- microglia: ramified immune cell surveying a spine
  {
    const sp = W.spines.find(s => s.type === 'thin' && !s.post) || W.spines[3], d0 = sp.dir.clone().add(perp(sp.dir).multiplyScalar(.8)).normalize();
    let mc = sp.headC.clone().addScaledVector(d0, 9); for (let k = 0; k < 30 && samples.some(p => p.distanceTo(mc) < 3.2); k++) mc = sp.headC.clone().add(rng.dir().multiplyScalar(9)).addScaledVector(sp.dir, 4);
    const MG = [ball(mc, 1.5, 1.25, .85, 1, rng.quat(), 20, 14)];
    const tip = sp.headC.clone().addScaledVector(sp.dir, sp.headR * .3).addScaledVector(perp(sp.dir), sp.headR + .25);
    MG.push(new Path([mc, mc.clone().lerp(tip, .35).add(rng.dir().multiplyScalar(1.2)), mc.clone().lerp(tip, .7).add(rng.dir().multiplyScalar(.8)), tip], .3).tube(7, 0, undefined, (s) => .09 + .32 * Math.exp(-s / 2)), ball(tip, .2, 1.3, .7, 1.3));
    for (let k = 0; k < 7; k++) { const d = rng.dir(), w = wander(mc.clone().addScaledVector(d, 1), d, rng.range(5, 10), rng, 1.3, .5), P = new Path(w, .4); MG.push(P.tube(6, 0, undefined, (s) => .07 + .3 * Math.exp(-s / 2)));
      for (let j = 0; j < 4; j++) { const a = P.at(rng.range(1.5, P.len)), w2 = wander(a.p, rng.dir(), rng.range(1.5, 4), rng, .8, .6), P2 = new Path(w2, .3); MG.push(P2.tube(5, 0, undefined, () => .05), ball(P2.at(P2.len).p, .1)); } }
    mesh(MG, soft(0xffa94d, .62, { depthWrite: true }), 'microglia'); site('microglia', mc.clone().addScaledVector(d0, 7).addScaledVector(sp.dir, 3), mc, 'Microglia', 30);
    tour('Microglia surveying a synapse', mc.clone().addScaledVector(d0, 6).addScaledVector(sp.dir, 4), tip, 'The brain\'s resident immune cell. Its fine processes touch synapses every hour or so and prune the weak ones.');
  }

  // ---------- electrical synapse: connexin-36 gap-junction plaque onto an interneuron dendrite
  {
    const D = dends[Math.min(2, dends.length - 1)], s = D.len * .45, o = D.off(s, 2.1, -1), nrm = o.nrm, tan = o.t.clone().cross(nrm).normalize(), r2 = 1.3, gap = .024;
    const cc = o.p.clone().addScaledVector(nrm, gap + r2), pts = [-14, -6, -2, 0, 2, 6, 14].map(u => cc.clone().addScaledVector(tan, u).addScaledVector(nrm, .012 * u * u * (Math.abs(u) > 2 ? 1 : 0)));
    add(new THREE.Mesh(new Path(pts, .4).tube(20, 0, undefined, () => r2), soft(0xb197fc, .3)), 'interneuron_dend');
    const a = .03; for (let i = -4; i <= 4; i++) for (let j = -4; j <= 4; j++) { const x = (i + (j & 1) * .5) * a, y = j * a * .866; if (x * x + y * y > .11 * .11) continue;
      const p = o.p.clone().addScaledVector(o.t, x).addScaledVector(tan, y), sp = rng() * TAU; put('gap_junction', p, qFromY(nrm, sp)); put('gap_junction', p.clone().addScaledVector(nrm, gap), qFromY(nrm.clone().negate(), -sp)); }
    site('gap_junction', o.p.clone().addScaledVector(tan, .5).addScaledVector(nrm, .012).addScaledVector(o.t, .25), o.p.clone().addScaledVector(nrm, .012), 'Gap junction', 6); site('interneuron_dend', cc.clone().addScaledVector(nrm, 4).addScaledVector(o.t, 3), cc);
    tour('Electrical synapse (gap junction)', o.p.clone().addScaledVector(tan, .42).addScaledVector(nrm, .012).addScaledVector(o.t, .2), o.p.clone().addScaledVector(nrm, .012), 'Two membranes only ~3.5 nm apart, bridged by connexin-36 channels. Ions flow straight from one neuron into the other — no transmitter, no delay.');
  }

  // ---------- chandelier-cell cartridge on the axon initial segment + cisternal organelle inside it
  {
    const ang = 2.4, CG = [], off = (s, d) => ax.off(s, ang, ax.at(s).r + d), line = [];
    for (let s = 6; s <= 20; s += 2) line.push(off(s, 1.0 + .12 * Math.sin(s * 1.7)).p);
    line.unshift(line[0].clone().addScaledVector(off(6, 1).nrm, 9).addScaledVector(ax.at(6).t, -3)); CG.push(new Path(line, .4).tube(8, 0, undefined, () => .13));
    for (let s = 9; s <= 18.5; s += 1.9) {
      const o = off(s, 0), r = .5, az = o.p.clone().addScaledVector(o.nrm, .05), c = az.clone().addScaledVector(o.nrm, r * .8); CG.push(ball(c, r, 1, 1, 1, null, 18, 12)); W.boutons.push({ c, r, az, axis: o.nrm, kind: 'gaba' });
      const e1 = o.t, e2 = o.t.clone().cross(o.nrm).normalize(), dp = (y) => { const rr = .28 * Math.sqrt(rng()), a = rng() * TAU; return az.clone().addScaledVector(e1, rr * Math.cos(a)).addScaledVector(e2, rr * Math.sin(a)).addScaledVector(o.nrm, y); };
      for (let k = 0; k < 14; k++) put('gabaa', dp(-.05), qFromY(o.nrm, rng() * TAU)); for (let k = 0; k < 10; k++) put('gephyrin', dp(-.085), qFromY(o.nrm, rng() * TAU));
      for (let k = 0; k < 26; k++) { const p = c.clone().add(rng.dir().multiplyScalar((r - .08) * Math.cbrt(rng()))); put('sv_gaba', p, rng.quat(), V3(1, .8, 1)); }
    }
    mesh(CG, soft(0xff7eb6, .34), 'chandelier'); const m = off(13.5, 0);
    site('chandelier', m.p.clone().addScaledVector(m.nrm, 5).addScaledVector(m.t, -2), m.p, 'Chandelier cartridge', 18);
    tour('Chandelier cartridge on the AIS', m.p.clone().addScaledVector(m.nrm, 4).addScaledVector(m.t.clone().cross(m.nrm), 2.5).addScaledVector(m.t, -3), m.p, 'An axo-axonic interneuron lines its boutons up like candles along the initial segment — a GABA veto right where spikes start.');
    const ci = ax.off(12.2, ang + 2.2, -.55), cn = ci.nrm, CI = []; for (let k = 0; k < 5; k++) CI.push(disc(ci.p.clone().addScaledVector(cn, -k * .075), cn, .26 - .015 * k, .03)); for (let k = 0; k < 4; k++) CI.push(disc(ci.p.clone().addScaledVector(cn, -k * .075 - .037), cn, .2, .012, 12));
    const cm = mesh(CI, soft(0x38d9a9, .75, { depthWrite: true }), 'cisternal'); void cm; site('cisternal', ci.p.clone().addScaledVector(ci.t, -.9).addScaledVector(cn, -.3), ci.p, 'Cisternal organelle', 5);
  }

  // ---------- nuclear bodies
  {
    const SG = [], CB = [], nc = W.nuc.c, nl = W.nucleolus; let first = null;
    for (let i = 0, made = 0; i < 200 && made < 9; i++) { const c = nc.clone().add(rng.dir().multiplyScalar(rng.range(1.2, W.nuc.r - 1))); if (c.distanceTo(nl.c) < nl.r + .9) continue; made++; first ||= c;
      for (let k = 0; k < 5; k++) SG.push(ball(c.clone().add(rng.dir().multiplyScalar(.28 * (k > 0))), rng.range(.22, .36), rng.range(.8, 1.3), rng.range(.8, 1.2), 1, rng.quat(), 12, 8)); }
    mesh(SG, soft(0xffd6a5, .5, { depthWrite: true, roughness: .8 }), 'speckle'); site('speckle', first.clone().add(V3(.9, .3, .9)), first, 'Nuclear speckle', 5);
    const cb = nl.c.clone().add(rng.dir().multiplyScalar(nl.r + .45)); CB.push(ball(cb, .24, 1, 1, 1, null, 16, 12), ball(cb.clone().add(V3(.3, .12, 0)), .13, 1, 1, 1, null, 12, 8));
    mesh(CB, solid(0x74c0fc, { roughness: .5 }), 'cajal'); site('cajal', cb.clone().add(rng.dir().multiplyScalar(1.1)), cb, 'Cajal body', 5);
  }
  // ---------- stress granules / P-bodies in the soma, Golgi outposts in dendrites
  {
    const PB = []; let first = null;
    for (let i = 0, made = 0; i < 300 && made < 8; i++) { const d = rng.dir(), c = somaSurf(d).p.clone().multiplyScalar(rng.range(.66, .86)); if (c.distanceTo(W.nuc.c) < W.nuc.r + 1.2 || W.golgi.some(g => g.c.distanceTo(c) < g.r + .6) || W.mitos.some(m => segD(c, m.a, m.b) < m.r + .4)) continue; made++; first ||= c;
      for (let k = 0; k < 7; k++) PB.push(ball(c.clone().add(rng.dir().multiplyScalar(.2 * Math.cbrt(rng()) * (k > 0))), rng.range(.09, .17), 1, 1, 1, null, 10, 8)); }
    mesh(PB, solid(0xff8fab, { roughness: .75 }), 'p_body'); site('p_body', first.clone().add(rng.dir().multiplyScalar(1.1)), first, 'P-body / stress granule', 5);
    const GO = []; let fo = null;
    for (const D of dends.slice(0, 4)) { const s = Math.min(D.len * .4, 11), o = D.off(s, rng() * TAU, -.45), n = o.nrm; fo ||= o;
      for (let k = 0; k < 4; k++) GO.push(disc(o.p.clone().addScaledVector(o.t, (k - 1.5) * .07), o.t, .2 - .02 * Math.abs(k - 1.5), .028, 18)); for (let k = 0; k < 5; k++) GO.push(ball(o.p.clone().addScaledVector(o.t, rng.range(-.2, .2)).addScaledVector(n, rng.range(-.3, .3)).addScaledVector(o.t.clone().cross(n), rng.range(-.3, .3)), .035, 1, 1, 1, null, 8, 6)); }
    mesh(GO, soft(0xffc078, .8, { depthWrite: true }), 'golgi_outpost'); site('golgi_outpost', fo.p.clone().addScaledVector(fo.nrm, -.6).addScaledVector(fo.t, -.8), fo.p, 'Golgi outpost', 5);
  }
  // ---------- ER–plasma-membrane junctions with Kv2.1 clusters on the soma
  {
    const EP = []; let first = null;
    for (let i = 0, made = 0; i < 200 && made < 8; i++) { const o = somaSurf(rng.dir()); if (nearRoot(o.p, 3.4) || nearBouton(o.p, 2.6)) continue; made++; first ||= o;
      const ex = perp(o.n), ey = o.n.clone().cross(ex); EP.push(disc(o.p.clone().addScaledVector(o.n, -.075), o.n, .62, .035, 28), disc(o.p.clone().addScaledVector(o.n, -.13), o.n, .5, .03, 24));
      for (let k = 0; k < 46; k++) { const a = rng() * TAU, rr = .56 * Math.sqrt(rng()); put('kv2', o.p.clone().addScaledVector(ex, rr * Math.cos(a)).addScaledVector(ey, rr * Math.sin(a)), qFromY(o.n, rng() * TAU)); }
      for (let k = 0; k < 10; k++) { const a = rng() * TAU, rr = .5 * Math.sqrt(rng()); put('ryr', o.p.clone().addScaledVector(ex, rr * Math.cos(a)).addScaledVector(ey, rr * Math.sin(a)).addScaledVector(o.n, -.058), qFromY(o.n, rng() * TAU), .8); } }
    mesh(EP, soft(0x4fd1c5, .6, { depthWrite: true }), 'erpm'); site('erpm', first.p.clone().addScaledVector(first.n, -1.3).addScaledVector(perp(first.n), .9), first.p, 'ER–PM junction', 7); site('kv2', first.p.clone().addScaledVector(first.n, .35).addScaledVector(perp(first.n), .5), first.p);
    tour('ER–plasma-membrane junction', first.p.clone().addScaledVector(first.n, -1.1).addScaledVector(perp(first.n), .8), first.p, 'A subsurface cistern of ER pressed against the membrane under a cluster of Kv2.1 channels, with ryanodine receptors facing them — a calcium micro-domain.');
  }
  // ---------- HCN "pacemaker" channels, densest in distal apical dendrites
  { let f = null; for (let i = 0; i < 420 * Q; i++) { const D = rng.pick(dends), s = D.len * (1 - rng() * rng() * .8), o = D.off(s, rng() * TAU, -1); put('hcn', o.p, qFromY(o.nrm, rng() * TAU)); f ||= o; } site('hcn', f.p.clone().addScaledVector(f.nrm, .22).addScaledVector(f.t, .1), f.p); }
}
const _m = new THREE.Matrix4(), _q = new THREE.Quaternion(), _q2 = new THREE.Quaternion(), _s = V3(), _x = V3(1, 0, 0);
export function updateExtras(dt, t) {
  const R = extras.rbc; if (!R) return;
  for (let i = 0; i < R.n; i++) { const p = R.ph[i]; p[0] = (p[0] + dt * 2.2) % R.V.len; const a = R.V.at(p[0]); a.p.addScaledVector(a.n, p[2]).addScaledVector(a.b, p[3]);
    _q.setFromUnitVectors(YA, a.t); _q2.setFromAxisAngle(_x, .5 + .15 * Math.sin(t * 1.3 + p[1])); _q.multiply(_q2); const k = smooth(Math.min(p[0], R.V.len - p[0]) / 3);
    R.mesh.setMatrixAt(i, _m.compose(a.p, _q, _s.set(k, k, k))); }
  R.mesh.instanceMatrix.needsUpdate = true;
}
