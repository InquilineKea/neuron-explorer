import * as THREE from 'three';
import { W, V3, TAU, Path, add, put, site, tour, solid, soft, membraneMat, qFromY, qBasis, mergeRaw, sheetGeo, somaSurf, ellipsoid, inCone, clamp, smooth, matFor } from './world.js';
import { INFO } from './data.js';
import { PGEO } from './proteins.js';
import { mito } from './organelles.js';

export const MT_R = 0.0375;
const perp = (d) => (Math.abs(d.y) < 0.9 ? V3(0, 1, 0) : V3(1, 0, 0)).cross(d).normalize();
function lathe(prof, base, dir, seg = 20) {
  const g = new THREE.LatheGeometry(prof.map(p => new THREE.Vector2(Math.max(p[0], 1e-4), p[1])), seg);
  g.applyQuaternion(qFromY(dir)); g.translate(base.x, base.y, base.z); return g;
}
function wander(start, dir, len, rng, step = 5, jit = 0.22) {
  const pts = [start.clone()], bias = dir.clone().normalize(); let d = bias.clone(), p = start.clone();
  for (let l = 0; l < len; l += step) { d.add(rng.dir().multiplyScalar(jit)).addScaledVector(bias, 0.1).normalize(); p = p.clone().addScaledVector(d, step); pts.push(p); }
  return pts;
}
const capTube = (P, radial, s0, tip = 0.6) => P.tube(radial, s0, P.len, (s, r) => r * Math.sqrt(clamp((P.len - s) / tip, 0.0004, 1)));
const GEO = { dend: [], post: [], spine_mushroom: [], spine_thin: [], spine_stubby: [], filopodium: [], bouton: [], bouton_gaba: [], mt: [], nf: [], ser: [], astro: [], myelin: [], oligo: [], nax: [], term: [] };
const dends = [];
let ELL;

// ------------------------------------------------------------------ morphology
export function buildMorphology(rng) {
  const roots = W.somaRoots = []; ELL = { c: W.soma.c, r: W.soma.r };
  const primary = (kind, dir, len, rfn, label, jit) => {
    const start = somaSurf(dir).p.multiplyScalar(0.72);
    // real neurites are tortuous and their calibre wobbles: more curvature, plus a slow and a fast radius modulation
    const ph = rng() * TAU, vary = (x) => 1 + smooth((x - 3) / 5) * (.11 * Math.sin(x * .62 + ph) + .07 * Math.sin(x * 1.9 + ph * 2.3));
    const P = new Path(wander(start, dir, len, rng, 4, jit * (kind === 'axon' ? 2.4 : 1.7)), 0.4); P.setRadius(kind === 'cilium' ? rfn : (x, L) => rfn(x, L) * vary(x)); P.kind = kind; P.label = label; W.neurites.push(P);
    let sx = 0; while (sx < 8 && ellipsoid(P.at(sx).p) < 1) sx += 0.1; P.sx = sx;
    const r = P.at(sx).r; roots.push({ a: P.at(0).p, b: P.at(sx + 1.2).p, ra: r, rb: r });
    return P;
  };
  // dendrites
  const branchRoots = [];
  const defs = [[V3(.05, 1, .05), 62, 1.45, .62, 3, 'Apical dendrite'], [V3(-.85, -.35, .5), 40, 1.0, .5, 1, 'Basal dendrite'], [V3(.1, -.55, .9), 38, 1.0, .5, 1, 'Basal dendrite'], [V3(-.3, -.6, -.85), 40, 1.0, .5, 1, 'Basal dendrite'], [V3(-.9, .35, -.45), 36, .95, .5, 1, 'Basal dendrite']];
  const CT = W.CT;
  if (CT.dend) defs.splice(0, defs.length, ...CT.dend.map(([x, y, z, len, r0, r1, nb, label]) => [V3(x, y, z), len, r0, r1, nb, label]));
  if (W.DA) defs.splice(0, defs.length, [V3(.25, 1, .1), 68, 1.5, .72, 1, 'Dendrite'], [V3(-.9, -.15, .45), 60, 1.35, .68, 1, 'Dendrite'], [V3(.05, -.7, .8), 52, 1.25, .62, 0, 'Dendrite (to pars reticulata)'], [V3(-.35, -.45, -.85), 56, 1.3, .65, 1, 'Dendrite']);
  for (const [dir, len, r0, r1, nb, label] of defs) {
    const P = primary('dendrite', dir, len, (s) => r1 + (r0 - r1) * Math.exp(-s / len * 3) + 0.7 * Math.exp(-s / 2.5), label, 0.2);
    P.s0 = 0; dends.push(P); GEO.dend.push(capTube(P, 18, 0));
    for (let k = 0; k < nb; k++) {
      const s = P.len * (nb > 3 ? .16 + .72 * k / nb : 0.3 + 0.2 * k), a = P.at(s), ph = rng() * TAU;
      const side = a.n.clone().multiplyScalar(Math.cos(ph)).addScaledVector(a.b, Math.sin(ph));
      if (CT.planar) { side.z *= .12; side.x = (k % 2 ? -1 : 1) * Math.abs(side.x); side.normalize(); } // Purkinje arbors are flat fans
      const bl = (P.len - s) * (CT.planar ? 1.1 : 0.8), br = a.r * 0.7;
      const B = new Path(wander(a.p, a.t.clone().multiplyScalar(.72).addScaledVector(side, .7), bl, rng, 4, .2), 0.4);
      B.setRadius((ss) => Math.max(.4, br * (1 - .4 * ss / bl))); B.kind = 'dendrite'; B.label = label + ' branch'; B.s0 = a.r * 0.9; W.neurites.push(B); dends.push(B);
      const rr = B.at(0).r * 0.97; branchRoots.push({ a: a.p, b: B.at(a.r * 1.7).p, ra: rr, rb: rr });
      B.d0 = s; { const g = capTube(B, 14, B.s0), u = g.attributes.uv; for (let i = 0; i < u.count; i++) u.setX(i, u.getX(i) + s); GEO.dend.push(g); }
    }
  }
  W.dendMat = membraneMat(0x58c4dd, { opacity: 0.27, ell: ELL, sub: branchRoots, volt: 1, vlen: 70, cut: [3.5, 45] });
  add(new THREE.Mesh(mergeRaw(GEO.dend), W.dendMat), 'dendrite');
  { const a = dends[0].at(22); site('dendrite', a.p.clone().addScaledVector(a.n, 7), a.p, W.DA || CT.dend ? 'Primary dendrite' : 'Apical dendrite', 40); tour('Inside a dendrite', dends[0].at(13).p, dends[0].at(20).p, 'Microtubule tracks, smooth ER, mitochondria — and spines branching off on all sides.'); }
  // axon
  const ax = primary('axon', V3(1, -.25, .1), 100, (s) => 0.55 + 2.0 * Math.exp(-s / 2.6), 'Axon', 0.1);
  W.axon = { path: ax, len: ax.len, ais: [7.5, 20], internodes: W.DA || CT.bare ? [] : [[22, 42], [44, 64], [66, 86]] };
  // cilium
  const ci = primary('cilium', V3(.55, .55, -.63), 9, () => 0.3, 'Primary cilium', 0.05); W.cilium = ci;
  add(new THREE.Mesh(capTube(ci, 12, 0, .3), membraneMat(0xa3e635, { opacity: .3, ell: ELL, cut: null })), 'cilium');
  for (let i = 0; i < 40; i++) { const o = ci.off(rng.range(ci.sx + .3, ci.len - .3), rng() * TAU, -1); put('gpcr', o.p, qFromY(o.nrm, rng() * TAU)); }
  // soma membrane
  const sg = new THREE.SphereGeometry(1, 96, 64); sg.scale(W.soma.r.x, W.soma.r.y, W.soma.r.z); sg.computeVertexNormals();
  add(new THREE.Mesh(sg, membraneMat(0x4aa8ff, { opacity: 0.2, sub: roots, volt: 2, cut: [9, 130] })), 'soma');
  site('soma', V3(6, 6, 30), V3(0, 0, 0), 'Soma (cell body)', 70);
}

// ------------------------------------------------------------------ spines & synapses
function clear(c, r, self) {
  if (ellipsoid(c) < 1.35) return false;
  for (const b of W.boutons) if (b.c.distanceTo(c) < b.r + r + .15) return false;
  for (const s of W.spines) if (s !== self && s.headC.distanceTo(c) < s.headR + r + .1) return false;
  for (const n of W.neurites) for (let i = 0; i < n.S.length; i += 2) if (n.S[i].p.distanceTo(c) < n.S[i].r + r + .15) return false;
  return true;
}
function makeSpine(type, base, dir, sc, rng, o = {}) {
  let prof, R, yc, top = null, n;
  const headProf = (t0) => { const out = []; for (let i = 0; i <= 9; i++) { const th = t0 + (Math.asin(.8) - t0) * i / 9; out.push([R * Math.cos(th), yc + R * Math.sin(th)]); } out.push([0, yc + .8 * R]); return out; };
  if (type === 'mushroom' || type === 'thin') {
    const m = type === 'mushroom'; n = (m ? .13 : .09) * sc; R = (m ? .5 : .27) * sc; const ln = (m ? .8 : 1.25) * sc; yc = ln + .75 * R; top = yc + .8 * R;
    prof = [[1.9 * n, -.03], [1.25 * n, .12 * sc], [n, .3 * sc], [n, ln * .9], ...headProf(-Math.acos(1.3 * n / R))];
  } else if (type === 'stubby') { R = .42 * sc; yc = .3 * sc; top = yc + .8 * R; prof = [[R * 1.02, -.03], ...headProf(-.15)]; }
  else { R = .1 * sc; yc = 2.9 * sc; prof = [[.16 * sc, -.03], [.09 * sc, .3 * sc], [.08 * sc, 2.6 * sc], [.055 * sc, 2.9 * sc], [0, 3 * sc]]; }
  const sp = { type, base, dir, sc, headC: base.clone().addScaledVector(dir, yc), headR: R, post: !!o.post, hero: !!o.hero };
  if (!o.force && type !== 'stubby' && !clear(sp.headC, R, null)) return null;
  if (top !== null) {
    const r = clamp(R * 1.15, .5, 1.3), az = base.clone().addScaledVector(dir, top + .07), c = az.clone().addScaledVector(dir, .8 * r);
    if (!o.force && !clear(c, r, null)) return null;
    sp.az = az; sp.bt = { c, r, az, axis: dir, kind: 'glu' }; W.boutons.push(sp.bt);
    const bp = [[0, 0], [.6 * r, 0]]; for (let i = 0; i <= 12; i++) { const th = -Math.asin(.8) + (Math.PI / 2 + Math.asin(.8)) * i / 12; bp.push([r * Math.cos(th), .8 * r + r * Math.sin(th)]); }
    GEO.bouton.push(lathe(bp, az, dir, 22));
    if (!o.noStub) { const ez = perp(dir).applyAxisAngle(dir, rng() * TAU), k = dir.clone().multiplyScalar(r * .25); GEO.bouton.push(new Path([c.clone().addScaledVector(ez, -4.5).addScaledVector(dir, 1.3), c.clone().addScaledVector(ez, -.8 * r).add(k), c.clone().addScaledVector(ez, .8 * r).add(k), c.clone().addScaledVector(ez, 4.5).addScaledVector(dir, .9)], .3).tube(10, 0, undefined, (s) => .2)); }
  }
  GEO[type === 'filopodium' ? 'filopodium' : 'spine_' + type].push(lathe(prof, base, dir, type === 'mushroom' ? 22 : 14));
  W.spines.push(sp);
  // spine cytoskeleton & local machinery
  const Q = W.Q, hero = sp.hero, ex = perp(dir), ez = dir.clone().cross(ex);
  const nA = type === 'filopodium' ? 8 : hero ? 14 : 4, lenN = type === 'filopodium' ? 2.8 * sc : yc - R * .5;
  if (type !== 'stubby') for (let i = 0; i < nA; i++) { const a = rng() * TAU, rr = (n || .08 * sc) * .6 * Math.sqrt(rng()); put('actin_f', base.clone().addScaledVector(ex, rr * Math.cos(a)).addScaledVector(ez, rr * Math.sin(a)).addScaledVector(dir, lenN * .5), qFromY(dir), V3(.0105, lenN * rng.range(.7, 1), .0105)); }
  if (top !== null) {
    for (let i = 0, m = hero ? 130 : Math.round(12 * Q); i < m; i++) { const p = sp.headC.clone().add(rng.dir().multiplyScalar(R * .82 * Math.cbrt(rng()))); if (p.clone().sub(sp.az).dot(dir) > -.3) continue; put('actin_f', p, rng.quat(), V3(.0105, rng.range(.2, .5) * R, .0105)); if (hero && i % 3 === 0) put('arp23', p, rng.quat()); }
    if (type === 'mushroom') {
      if (sc > 1.85 || hero) for (let i = 0; i < 3; i++) put('spine_apparatus', base.clone().addScaledVector(dir, yc - R * .55 + i * .07), qFromY(dir), V3(R * .32, .025, R * .32));
      put('recycling_endosome', sp.headC.clone().addScaledVector(ex, R * .45).addScaledVector(dir, -R * .2), rng.quat(), .11);
      if (hero) for (let i = 0; i < 3; i++) { const a = rng() * TAU, u = V3().addScaledVector(ex, Math.cos(a)).addScaledVector(ez, Math.sin(a)); put('myosin5', base.clone().addScaledVector(u, n * .3).addScaledVector(dir, .3 * sc + i * .25 * sc), qBasis(u.clone().cross(dir), u, dir)); }
    }
    for (let i = 0, m = hero ? 6 : 3; i < m; i++) put('polysome', base.clone().addScaledVector(dir, -.25).add(rng.dir().multiplyScalar(.14)), rng.quat());
    synapse(sp, rng);
  }
  return sp;
}
function synapse(sp, rng) {
  const { az, dir: axis, bt, hero } = sp, Q = W.Q, R = sp.headR, Rs = .6 * Math.min(R, bt.r);
  const ex = perp(axis), ez = axis.clone().cross(ex), down = axis.clone().negate(), yP = -.07;
  const at = (r, th, y) => az.clone().addScaledVector(ex, r * Math.cos(th)).addScaledVector(ez, r * Math.sin(th)).addScaledVector(axis, y);
  const dp = (k, y) => at(Rs * k * Math.sqrt(rng()), rng() * TAU, y);
  const up = () => qFromY(axis, rng() * TAU), dn = () => qFromY(down, rng() * TAU);
  const N = (h, l) => hero ? Math.max(1, Math.round(h)) : Math.max(1, Math.round(l * Q));
  const A = Rs * Rs / .36;   // area factor relative to a big synapse
  // --- postsynaptic density
  put('psd', at(0, 0, yP - .075), qFromY(axis), V3(Rs * .97, .11, Rs * .97));
  // Receptors are not spread evenly: they sit in ~80 nm nanodomains that line up with presynaptic release sites
  // ("trans-synaptic nanocolumns", Tang et al. 2016; MacGillavry et al. 2013).
  const doms = Array.from({ length: hero ? 3 : 1 + (rng() < .5) }, () => { const r = Rs * .55 * Math.sqrt(rng()), th = rng() * TAU; return [r * Math.cos(th), r * Math.sin(th)]; });
  const nd = (y, f = .7, sd = .075) => { if (rng() > f) return dp(.92, y); const d = rng.pick(doms), r = sd * Math.sqrt(-2 * Math.log(1 - rng() * .98)), th = rng() * TAU; return az.clone().addScaledVector(ex, d[0] + r * Math.cos(th)).addScaledVector(ez, d[1] + r * Math.sin(th)).addScaledVector(axis, y); };
  sp.doms = doms;
  for (let i = N(50 * A, 6); i--;) { const p = nd(yP); put('ampar', p, up()); if (i % 2 === 0 || hero) put('tarp', p.clone().addScaledVector(ex, .016).addScaledVector(ez, rng.range(-.012, .012)), up()); }
  for (let i = N(14 * A, 2); i--;) put('densin', dp(.9, yP - .012), up());
  for (let i = N(12 * A, 2); i--;) put('akap79', nd(yP - .022, .5), qFromY(axis, rng() * TAU));
  for (let i = N(18 * A, 2); i--;) put('irsp53', dp(.9, yP - .09), rng.quat());
  for (let i = N(10 * A, 1); i--;) put('kalirin', nd(yP - .03, .5), up());
  for (let i = N(18, 2); i--;) put('cortactin', dp(.9, yP - rng.range(.13, .2)), up());
  for (let i = N(18, 2); i--;) put('drebrin', dp(.7, yP - rng.range(.2, Math.max(.25, R * .8))), rng.quat());
  for (let i = N(14, 2); i--;) put('actinin', dp(.8, yP - rng.range(.16, Math.max(.2, R * .7))), rng.quat());
  for (let i = N(14, 2); i--;) put('spinophilin', dp(.85, yP - rng.range(.16, Math.max(.2, R * .9))), rng.quat());
  for (let i = N(70, 4); i--;) put('neurogranin', dp(.95, yP - rng.range(.04, Math.max(.1, R * 1.1))), rng.quat());
  for (let i = N(8, 1); i--;) put('pick1', at(Rs * rng.range(1.02, 1.15), rng() * TAU, yP - .02), rng.quat());
  for (let i = N(10, 1); i--;) put('lrrtm', nd(-.035, .6), up());
  for (let i = N(8, 1); i--;) put('ephb', at(Rs * rng.range(.75, .98), rng() * TAU, -.035), up());
  if (hero) for (let i = 0; i < 2; i++) put('arc_capsid', at(Rs * 1.1, rng() * TAU, yP - rng.range(.3, .5)), rng.quat());
  for (let i = N(16 * A, 2); i--;) put('nmdar', dp(.6, yP), up());
  for (let i = N(10, 1); i--;) put('mglur', at(Rs * rng.range(.93, 1), rng() * TAU, yP), up());
  for (let i = N(90 * A, 8); i--;) put('psd95', nd(yP - .008, .6, .09), up());
  for (let i = N(40 * A, 3); i--;) put('gkap', dp(.95, yP - .05), up());
  for (let i = N(36 * A, 3); i--;) put('shank', dp(.95, yP - .075), up());
  for (let i = N(16 * A, 2); i--;) put('homer', dp(.8, yP - .135), up());
  for (let i = N(40 * A, 3); i--;) put('syngap', dp(.95, yP - .012), up());
  for (let i = N(60 * A, 3); i--;) put('camkii', dp(.95, yP - rng.range(.13, R * .7)), rng.quat());
  for (let i = N(18, 2); i--;) put('nrx_nlgn', dp(.9, -.035), up());
  for (let i = N(14, 2); i--;) put('ncad', at(Rs * rng.range(.9, 1), rng() * TAU, -.035), up());
  // --- active zone
  for (let i = N(26 * A, 3); i--;) put('cav2', nd(0, .65), dn());
  for (let i = N(16 * A, 3); i--;) put('bassoon', dp(.9, 0), up());
  for (let i = N(10 * A, 3); i--;) { const p = nd(.012, .65, .06); put('snare', p, up()); put('sv', p.clone().addScaledVector(axis, .072), rng.quat(), 1, hero ? 'sv' : 'svLo'); }
  let mA = null, mB = null; const mr = .24;
  if (bt.r > .75) { const c = bt.c.clone().addScaledVector(axis, bt.r * .42), u = ex.clone().applyAxisAngle(axis, rng() * TAU); mA = c.clone().addScaledVector(u, -bt.r * .42); mB = c.clone().addScaledVector(u, bt.r * .42); mito(mA, mB, mr, hero, rng); }
  const pool = [];
  for (let i = N(Math.round(190 * bt.r), 28), g = 0; i > 0 && g < 4000; g++) {
    const p = bt.c.clone().add(rng.dir().multiplyScalar((bt.r - .1) * Math.cbrt(rng())));
    if (p.clone().sub(az).dot(axis) < .16) continue;
    if (mA && distSeg(p, mA, mB) < mr + .08) continue;
    if (pool.some(q => q.distanceToSquared(p) < .0144)) continue;
    pool.push(p); i--; put('sv', p, rng.quat(), 1, hero ? 'sv' : 'svLo');
  }
  for (let i = N(110, 5); i--;) put('synapsin', rng.pick(pool).clone().add(rng.dir().multiplyScalar(.072)), rng.quat());
  for (let i = N(4, 1); i--;) put('dcv', bt.c.clone().add(rng.dir().multiplyScalar(bt.r * .6)).addScaledVector(axis, bt.r * .1), rng.quat());
  if (hero) {
    for (let i = 0; i < 3; i++) put('ccv', at(Rs * 1.15, rng() * TAU, .22 + i * .1), rng.quat());
    for (let i = 0; i < 30; i++) { const d = rng.dir(); if (d.dot(axis) < -.5) continue; put(rng.pick(['nka', 'pmca', 'gpcr', 'kv']), bt.c.clone().addScaledVector(d, bt.r), qFromY(d, rng() * TAU)); }
    // perisynaptic astrocyte leaflet with glutamate transporters
    const a0 = rng() * TAU, rad = (h) => .66 * Math.max(R, bt.r) + .16 + .55 * Math.abs(h) * Math.abs(h) * 2;
    const f = (u, v) => { const th = a0 + u * 4.3, h = (v - .5) * 1.3, d = V3().addScaledVector(ex, Math.cos(th)).addScaledVector(ez, Math.sin(th)); return { p: az.clone().addScaledVector(axis, h - .03).addScaledVector(d, rad(h)), n: d }; };
    GEO.astro.push(sheetGeo(f, 30, 12, .14));
    for (let i = 0; i < 70; i++) { const o = f(rng.range(.05, .95), rng.range(.1, .9)); put('eaat2', o.p.addScaledVector(o.n, -.07), qFromY(o.n.clone().negate(), rng() * TAU)); }
    if (!W.sites.astro_pap) { const o = f(.5, .5); site('astro_pap', o.p.clone().addScaledVector(o.n, 1.6), o.p, 'Astrocyte process', 6); }
  }
}
const distSeg = (p, a, b) => { const ab = b.clone().sub(a), t = clamp(p.clone().sub(a).dot(ab) / ab.lengthSq(), 0, 1); return p.distanceTo(a.clone().addScaledVector(ab, t)); };

// ------------------------------------------------------------------ everything in the neurites
export function buildNeurites(rng) {
  const Q = W.Q, mtTrack = (pts, sign, kind) => { const P = new Path(pts, .6); GEO.mt.push(P.tube(6, 0, P.len, () => MT_R)); const t = { P, sign, kind }; W.tracks.push(t); return t; };
  // ---------- dendrites
  let heroes = 0, ang = 0;
  dends.forEach((D, di) => {
    const s0 = D.s0 ? D.s0 + 1.2 : D.sx + 1.5;
    for (let k = 0, n = D.at(s0 + 3).r > .8 ? 9 : 6; k < n; k++) {
      const t = mtTrack(D.offsetPts(k / n * TAU + di, rng.range(.15, .6), Math.max(1.5, s0 - 1), D.len - 1.2, 1.5, .01), k % 3 ? 1 : -1, 'dend');
      for (let s = 1; s < t.P.len - 1; s += rng.range(.5, 1.1) / Q) { const a = t.P.at(s), ph = rng() * TAU, u = a.n.clone().multiplyScalar(Math.cos(ph)).addScaledVector(a.b, Math.sin(ph)); put('map2', a.p.addScaledVector(u, MT_R), qFromY(u)); }
    }
    for (let k = 0; k < 2; k++) GEO.ser.push(new Path(D.offsetPts(k * 3 + di, .42, s0, D.len - 1.5, 1.2, .25), .4).tube(7, 0, undefined, () => .09));
    for (let s = s0 + 3; s < D.len - 5; s += rng.range(9, 14)) { const a = rng() * TAU; mito(D.off(s, a, -.4).p, D.off(s + rng.range(2, 3.4), a + .3, -.4).p, Math.min(.3, D.at(s).r * .34), false, rng); }
    for (let s = s0; s < D.len - .5; s += .16 / Q) { const o = D.off(s, rng() * TAU, -1); put(rng.pick(['nka', 'nka', 'kv', 'kv', 'gpcr', 'cav1', 'pmca', 'glut3', 'trkb', 'ncam', 'k2p', 'ncx', 'integrin']), o.p, qFromY(o.nrm, rng() * TAU)); }
    for (let s = s0 + 4; s < D.len - 3; s += rng.range(7, 12)) put('rna_granule', D.off(s, rng() * TAU, -.5).p, rng.quat(), rng.range(.13, .2));
    for (let s = s0 + .6; s < D.len - .8; s += rng.range(1.9, 2.9) * (W.DA ? 4.5 : W.CT.spineGap || 1)) {
      ang += 2.4; const o = D.off(s, ang, -1), u = rng(), sp = makeSpine(u < .56 ? 'mushroom' : u < .8 ? 'thin' : u < .92 ? 'stubby' : 'filopodium', o.p.clone().addScaledVector(o.nrm, -.02), o.nrm, rng.range(1.55, 2.3), rng, { hero: di === 0 && heroes < 3 && s > 12 && u < .56 });
      if (sp && sp.hero) heroes++;
    }
  });
  // ---------- axon
  const ax = W.axon.path, AL = ax.len, AX = W.axon;
  const axMat = membraneMat(0x7dd3fc, { opacity: .3, ell: ELL, pulse: true, vlen: AL, cut: [.3, 40] });
  add(new THREE.Mesh(ax.tube(18, 0, AL), axMat), 'axon');
  const inMy = (s) => AX.internodes.some(n => s > n[0] && s < n[1]);
  const E = ax.at(AL).p, Et = ax.at(AL).t, En = ax.at(AL).n, Eb = ax.at(AL).b;
  // downstream neuron's dendrite + terminal arbor
  const postP = new Path(wander(E.clone().addScaledVector(Et, 11).addScaledVector(Eb, -16), Eb, 32, rng, 4, .08), .4); postP.setRadius(() => .72); postP.kind = 'dendrite'; postP.label = 'Dendrite of a downstream neuron'; postP.s0 = 0; W.neurites.push(postP);
  add(new THREE.Mesh(capTube(postP, 16, 0), membraneMat(0xb69cff, { opacity: .27 })), 'dendrite_post');
  const terms = [];
  for (let i = 0; i < 4; i++) {
    const a = postP.at(16 + (i - 1.5) * 3.1), d = E.clone().sub(a.p); d.addScaledVector(a.t, -d.dot(a.t)).normalize().applyAxisAngle(a.t, (i - 1.5) * .5);
    const sp = makeSpine('mushroom', a.p.clone().addScaledVector(d, .7), d, 2.2, rng, { post: true, hero: true, noStub: true, force: true });
    const c = sp.bt.c, T = new Path([ax.at(AL - .8).p, E.clone().lerp(c, .45).add(rng.dir().multiplyScalar(.8)), c.clone().addScaledVector(d, .8), c], .3); T.setRadius(() => .24); T.kind = 'terminal'; W.neurites.push(T);
    GEO.term.push(T.tube(12, .3, T.len - sp.bt.r * .7)); terms.push({ T, sp });
  }
  { const a = postP.at(16); for (const s of [4, 8, 25, 29]) { const o = postP.off(s, rng() * TAU, -1); makeSpine(rng() < .6 ? 'mushroom' : 'thin', o.p, o.nrm, 1.9, rng); }
    for (let k = 0; k < 6; k++) mtTrack(postP.offsetPts(k, .4, 1, postP.len - 1, 1.5), k % 2 ? 1 : -1, 'dend');
    site('dendrite_post', a.p.clone().addScaledVector(Et, 7), a.p, 'Downstream neuron', 30); }
  add(new THREE.Mesh(mergeRaw(GEO.term), membraneMat(0x7dd3fc, { opacity: .3 })), 'axon');
  // axonal microtubules (all plus-end-out); the first one continues into terminal 0 and is the track you ride
  const ridePts = ax.offsetPts(.6, .3, 2.5, AL - 1, 1.5); { const T = terms[0].T; for (let s = .8; s < T.len - .5; s += .7) ridePts.push(T.at(s).p); }
  const ride = mtTrack(ridePts, 1, 'axon'); W.rideTracks.push({ P: ride.P, name: 'axon' });
  for (let k = 1; k < 7; k++) mtTrack(ax.offsetPts(.6 + k / 7 * TAU, .22 + .3 * (k % 2), 2.5, AL - .8, 1.5), 1, 'axon');
  for (const t of W.tracks) if (t.kind === 'axon') for (let s = 1; s < t.P.len - 1; s += rng.range(.4, .9) / Q) { const a = t.P.at(s), ph = rng() * TAU, u = a.n.clone().multiplyScalar(Math.cos(ph)).addScaledVector(a.b, Math.sin(ph)); put('tau', a.p.addScaledVector(u, MT_R), qFromY(u)); }
  for (let k = 0; k < 12; k++) GEO.nf.push(new Path(ax.offsetPts(k * 1.9, .12 + .68 * ((k * .37) % 1), 3, AL - .5, 1.2, .03), .6).tube(4, 0, undefined, () => .015));
  GEO.ser.push(new Path(ax.offsetPts(2.2, .62, 2, AL - 1, 1.2, .12), .4).tube(7, 0, undefined, () => .07));
  // membrane-associated periodic skeleton: actin rings every 190 nm joined by spectrin
  for (let s = ax.sx + 1.5; s < AL - .3; s += .57) {
    const a = ax.at(s); put('actin_ring', a.p, qFromY(a.t), a.r - .035);
    for (let k = 0, n = Math.round(10 * Q); k < n; k++) { const o = ax.off(s + .285, k / n * TAU + s, a.r - .035); put('spectrin', o.p, qFromY(a.t), V3(.008, .56, .008)); }
  }
  // AIS
  const [a0, a1] = AX.ais;
  for (let i = 0; i < 1500 * Q; i++) { const s = rng.range(a0, a1), o = ax.off(s, rng() * TAU, -1), u = rng(); put(u < .5 ? 'nav' : u < .64 ? 'kcnq' : u < .9 ? 'ankyrin_g' : u < .96 ? 'nka' : 'ncam', o.p, qFromY(o.nrm, rng() * TAU)); }
  for (let i = 0; i < 160 * Q; i++) { const o = ax.off(rng.range(ax.sx, a0), rng() * TAU, -1); put(rng.pick(['nka', 'nav', 'kv', 'glut3']), o.p, qFromY(o.nrm, rng() * TAU)); }
  { const a = ax.at(13); site('ais', a.p.clone().addScaledVector(a.n, 4), a.p, 'Axon initial segment', 18); site('axon', ax.at(50).p.clone().addScaledVector(ax.at(50).n, 14), ax.at(50).p);
    tour('Axon initial segment', ax.at(10.5).p.clone().addScaledVector(ax.at(10.5).n, .25), ax.at(15).p, 'Where the action potential is born: a dense coat of Na⁺ channels held by ankyrin-G, over periodic actin rings.'); }
  // nodes of Ranvier, paranodes, juxtaparanodes, myelin
  AX.internodes.forEach(([s0, s1], k) => {
    for (const Rm of [.72, .9, 1.08, 1.26, 1.34]) GEO.myelin.push(ax.tube(20, s0, s1, (s, r) => r + .04 + (Rm - r - .04) * smooth(Math.min(s - s0, s1 - s) / 1.6)));
    for (const [e, sg] of [[s0, 1], [s1, -1]]) {
      for (let j = 0; j < 5; j++) { const a = ax.at(e + sg * (.12 + j * .2)); put('myelin_paranode', a.p, qFromY(a.t), V3(a.r + .08, a.r * 1.5, a.r + .08)); }
      for (let i = 0; i < 90 * Q; i++) { const o = ax.off(e + sg * rng.range(0, 1.1), rng() * TAU, -1); put('caspr', o.p, qFromY(o.nrm, rng() * TAU)); }
      for (let i = 0; i < 70 * Q; i++) { const o = ax.off(e + sg * rng.range(1.2, 2.6), rng() * TAU, -1); put('kv1', o.p, qFromY(o.nrm, rng() * TAU)); }
    }
    for (let i = 0; i < 60 * Q; i++) { const o = ax.off(rng.range(s0 + 3, s1 - 3), rng() * TAU, -1); put(rng.pick(['nka', 'nka', 'glut3']), o.p, qFromY(o.nrm, rng() * TAU)); }
    const nodeS = k ? [AX.internodes[k - 1][1], s0] : [AX.ais[1], s0];
    if (k) {
      const mid = (nodeS[0] + nodeS[1]) / 2, a = ax.at(mid);
      for (const ds of [-.6, 0, .6]) { const b = ax.at(mid + ds); put('node', b.p, qFromY(b.t), b.r + .02); }
      for (let i = 0; i < 620 * Q; i++) { const o = ax.off(rng.range(nodeS[0] + .15, nodeS[1] - .15), rng() * TAU, -1), u = rng(); put(u < .62 ? 'nav' : u < .74 ? 'kcnq' : u < .92 ? 'ankyrin_g' : 'nka', o.p, qFromY(o.nrm, rng() * TAU)); }
      mito(ax.off(mid - 2.6, 1, -.35).p, ax.off(mid - .6, 1.2, -.35).p, .2, false, rng);
      site('node', a.p.clone().addScaledVector(a.n, 3.2), a.p, 'Node of Ranvier', 16); site('myelin_paranode', a.p.clone().addScaledVector(a.n, 2.4).addScaledVector(a.t, 1.5), ax.at(s0 + .5).p);
      if (k === 1) tour('Node of Ranvier', a.p.clone().addScaledVector(a.n, 2.6).addScaledVector(a.t, -1.4), a.p, 'A gap in the myelin packed with Na⁺ channels, flanked by paranodal loops.');
    }
    for (let s = s0 + 5; s < s1 - 4; s += 9) mito(ax.off(s, s, -.35).p, ax.off(s + 2.2, s + .2, -.35).p, .2, false, rng);
  });
  if (GEO.myelin.length) { add(new THREE.Mesh(mergeRaw(GEO.myelin), soft(0xf5e6b8, .34, { roughness: .35 })), 'myelin');
  { const a = ax.at(32); site('myelin', a.p.clone().addScaledVector(a.n, 5), a.p, 'Myelin sheath', 24); } }
  for (let i = 0; i < 260 * Q; i++) { const o = ax.off(rng.range(87, AL - .5), rng() * TAU, -1); put(rng.pick(['nav', 'kv', 'nka', 'nka', 'gpcr', 'ncam']), o.p, qFromY(o.nrm, rng() * TAU)); }
  // oligodendrocyte and neighbouring axons
  { const m = ax.at(54), oc = m.p.clone().addScaledVector(m.n, 8).addScaledVector(m.b, 4); W.oligo = { c: oc, r: 2.3 };
    const og = new THREE.SphereGeometry(2.3, 32, 24); og.translate(oc.x, oc.y, oc.z); GEO.oligo.push(og);
    const proc = (to) => GEO.oligo.push(new Path([oc, oc.clone().lerp(to, .5).add(rng.dir().multiplyScalar(2)), to], .4).tube(10, 0, undefined, (s) => .16 + .3 * Math.exp(-s / 2)));
    for (const [s0, s1] of AX.internodes) { const a = ax.at((s0 + s1) / 2 + rng.range(-3, 3)); proc(a.p.clone().add(oc.clone().sub(a.p).normalize().multiplyScalar(1.3))); }
    for (const [dn, db] of [[5, -6], [13, 3], [9, 11]]) {
      const pts = []; for (let s = 16; s <= 92; s += 6) { const a = ax.at(s); pts.push(a.p.clone().addScaledVector(a.n, dn + Math.sin(s * .1 + dn) * 1.2).addScaledVector(a.b, db + Math.cos(s * .13) * 1.2)); }
      const NP = new Path(pts, .6); GEO.nax.push(NP.tube(8, 0, undefined, () => .4));
      for (const [u0, u1] of [[.03, .3], [.33, .62], [.65, .97]]) { const b0 = u0 * NP.len, b1 = u1 * NP.len; GEO.nax.push(NP.tube(14, b0, b1, (s) => .45 + .5 * smooth(Math.min(s - b0, b1 - s) / 1.5))); const a = NP.at((b0 + b1) / 2); if (a.p.distanceTo(oc) < 24) proc(a.p.clone().add(oc.clone().sub(a.p).normalize().multiplyScalar(.95))); }
      if (!W.sites.neighbor_axon) site('neighbor_axon', NP.at(NP.len / 2).p.clone().addScaledVector(m.n, 5), NP.at(NP.len / 2).p);
    }
    add(new THREE.Mesh(mergeRaw(GEO.oligo), soft(0xd9b382, .78, { depthWrite: true })), 'oligodendrocyte');
    add(new THREE.Mesh(mergeRaw(GEO.nax), soft(0xcfc3a4, .5, { depthWrite: true })), 'neighbor_axon');
    site('oligodendrocyte', oc.clone().addScaledVector(m.b, 9).addScaledVector(m.n, 3), oc, 'Oligodendrocyte', 40);
    tour('Myelin & oligodendrocyte', m.p.clone().addScaledVector(m.b, 13).addScaledVector(m.n, 3).addScaledVector(m.t, -12), m.p.clone().addScaledVector(m.n, 3), 'One oligodendrocyte wraps internodes on several axons. Watch action potentials jump node to node.'); }
  // ---------- soma: GABAergic boutons, cytoskeleton
  for (let i = 0, made = 0; i < 60 && made < 7; i++) {
    const o = somaSurf(rng.dir()); if (W.somaRoots.some(s => segClose(o.p, s, 3.2))) continue;
    const r = rng.range(.8, 1.05), az = o.p.clone().addScaledVector(o.n, .07), c = az.clone().addScaledVector(o.n, .8 * r);
    if (W.boutons.some(b => b.c.distanceTo(c) < b.r + r + 2)) continue; made++;
    const bt = { c, r, az, axis: o.n, kind: 'gaba' }; W.boutons.push(bt);
    const bp = [[0, 0], [.6 * r, 0]]; for (let j = 0; j <= 12; j++) { const th = -Math.asin(.8) + (Math.PI / 2 + Math.asin(.8)) * j / 12; bp.push([r * Math.cos(th), .8 * r + r * Math.sin(th)]); }
    GEO.bouton_gaba.push(lathe(bp, az, o.n, 22));
    const ez = perp(o.n).applyAxisAngle(o.n, rng() * TAU), kk = o.n.clone().multiplyScalar(r * .3);
    GEO.bouton_gaba.push(new Path([c.clone().addScaledVector(ez, -6).addScaledVector(o.n, 2.5), c.clone().addScaledVector(ez, -.8 * r).add(kk), c.clone().addScaledVector(ez, .8 * r).add(kk), c.clone().addScaledVector(ez, 6).addScaledVector(o.n, 2)], .3).tube(10, 0, undefined, () => .2));
    const ex = perp(o.n), e2 = o.n.clone().cross(ex), dp = (y) => { const rr = .55 * r * Math.sqrt(rng()), a = rng() * TAU; return az.clone().addScaledVector(ex, rr * Math.cos(a)).addScaledVector(e2, rr * Math.sin(a)).addScaledVector(o.n, y); };
    for (let k = 0; k < 40; k++) put('gabaa', dp(-.07), qFromY(o.n, rng() * TAU));
    for (let k = 0; k < 30; k++) put('gephyrin', dp(-.105), qFromY(o.n, rng() * TAU));
    for (let k = 0; k < 10; k++) put('cav2', dp(0), qFromY(o.n.clone().negate(), rng() * TAU));
    for (let k = 0; k < 6; k++) { const p = dp(.012); put('snare', p, qFromY(o.n, rng() * TAU)); put('sv_gaba', p.addScaledVector(o.n, .072), rng.quat(), V3(1, .8, 1)); }
    for (let k = 0; k < 70; k++) { const p = c.clone().add(rng.dir().multiplyScalar((r - .1) * Math.cbrt(rng()))); if (p.clone().sub(az).dot(o.n) > .16) put('sv_gaba', p, rng.quat(), V3(1, .8, 1)); }
    if (made === 1) { site('bouton_gaba', c.clone().addScaledVector(o.n, 3).addScaledVector(ex, 1.5), az, 'Inhibitory (GABA) synapse', 14); tour('Inhibitory synapse on the soma', az.clone().addScaledVector(ex, 1.5).addScaledVector(o.n, .3), az, 'A GABAergic bouton: GABA-A receptors over a gephyrin lattice.'); }
  }
  for (const pts of W.somaMT) mtTrack(pts, 1, 'soma');
  GEO.nf.push(...W.somaNF); GEO.ser.push(...W.serTubes);
  // ---------- merged meshes
  add(new THREE.Mesh(mergeRaw(GEO.mt), solid(0x69db7c, { roughness: .45 })), 'microtubule');
  add(new THREE.Mesh(mergeRaw(GEO.nf), solid(0xc4a7e7)), 'neurofilament');
  add(new THREE.Mesh(mergeRaw(GEO.ser), soft(0x4fd1c5, .55)), 'ser');
  const sm = (id, col, op) => GEO[id].length && add(new THREE.Mesh(mergeRaw(GEO[id]), membraneMat(col, { opacity: op })), id);
  sm('spine_mushroom', 0x6fd3ff, .3); sm('spine_thin', 0x7fb8ff, .3); sm('spine_stubby', 0x7aa5ff, .3); sm('filopodium', 0x8fd6c9, .32); sm('bouton', 0xffb86b, .26); sm('bouton_gaba', 0xff7eb6, .28);
  if (GEO.astro.length) add(new THREE.Mesh(mergeRaw(GEO.astro), soft(0x51cf66, .3)), 'astro_pap');
  { const a = dends[0].at(18), t = W.tracks.find(t => t.kind === 'dend'); site('microtubule', t.P.at(14).p.clone().addScaledVector(t.P.at(14).n, .5), t.P.at(15).p); site('neurofilament', ax.at(30).p, ax.at(34).p); site('actin_ring', ax.at(11).p, ax.at(14).p); site('spectrin', ax.at(11).p, ax.at(11.6).p.clone().addScaledVector(ax.at(11.6).n, .5)); }
  // ---------- labels & tour stops for the synapses
  const first = (t) => W.spines.find(s => s.type === t && !s.post), lab = (t, id, name) => { const s = first(t); if (s) site(id, s.headC.clone().addScaledVector(perp(s.dir), 3.2).addScaledVector(s.dir, .5), s.headC, name, 9); };
  lab('thin', 'spine_thin', 'Thin spine'); lab('stubby', 'spine_stubby', 'Stubby spine'); lab('filopodium', 'filopodium', 'Filopodium');
  const h = W.spines.find(s => s.hero && !s.post) || W.spines.find(s => s.hero);
  { const ex = perp(h.dir), d = h.dir, az = h.az;
    site('spine_mushroom', az.clone().addScaledVector(ex, 4).addScaledVector(d, -.6), az.clone().addScaledVector(d, -.5), 'Mushroom spine', 12);
    site('bouton', h.bt.c.clone().addScaledVector(ex, 3.4).addScaledVector(d, .8), h.bt.c, 'Presynaptic bouton', 10);
    site('psd', az.clone().addScaledVector(ex, .9).addScaledVector(d, -.5), az.clone().addScaledVector(d, -.1), 'Postsynaptic density', 5);
    site('sv', h.bt.c.clone().addScaledVector(d, .1).addScaledVector(ex, .35), h.bt.c.clone().addScaledVector(d, -.3)); site('glutamate', az.clone().addScaledVector(ex, 1.1).addScaledVector(d, .15), az); site('calcium', h.headC.clone().addScaledVector(d, -.4), az);
    tour('Mushroom spine synapse', az.clone().addScaledVector(ex, 3.6).addScaledVector(d, .1), az, 'Bouton above, bulbous spine head below, astrocyte leaflet wrapped around the cleft.');
    tour('Inside the presynaptic bouton', h.bt.c.clone().addScaledVector(d, .35).addScaledVector(ex, .3), az, 'Hundreds of protein-studded synaptic vesicles; docked ones sit on SNARE complexes at the active zone.');
    tour('Synaptic cleft', az.clone().addScaledVector(ex, .78).addScaledVector(d, -.03), az.clone().addScaledVector(d, -.04), 'Just 20 nm wide. Neurexin–neuroligin bridges span it; AMPA and NMDA receptors reach up from below.');
    tour('Inside the spine head — the PSD', h.headC.clone().addScaledVector(d, -h.headR * .35).addScaledVector(ex, .15), az, 'Looking up at the postsynaptic density: receptors, PSD-95, Shank, Homer, CaMKII and branched actin.'); }
  { const t = terms[0], d = t.sp.dir, ex = perp(d); tour('Axon terminals on the next neuron', E.clone().addScaledVector(En, 5).addScaledVector(Et, 2), t.sp.az, 'The axon ends in boutons on the mushroom spines of a downstream dendrite.'); site('dcv', t.sp.bt.c, t.sp.az); }
}
const segClose = (p, s, r) => { const ab = s.b.clone().sub(s.a), t = clamp(p.clone().sub(s.a).dot(ab) / ab.lengthSq(), 0, 1.6); return p.distanceTo(s.a.clone().addScaledVector(ab, t)) < r; };

// ------------------------------------------------------------------ moving motors & cargo
const CARGO = { kinesin: [['svp', .09], ['svp', .09], ['secretory', .13], ['dcv', 1], ['mito_cargo', .3], ['rna_granule', .15], ['recycling_endosome', .12]], dynein: [['sig_endosome', .14], ['sig_endosome', .12], ['auto_cargo', .26], ['mito_cargo', .3], ['lysosome', .2]] };
const motors = [], meshes = {};
export function buildTraffic(rng) {
  const count = {};
  for (const t of W.tracks) {
    const n = Math.max(1, Math.round(t.P.len / (t.kind === 'soma' ? 5 : 7) * W.Q));
    for (let i = 0; i < n; i++) {
      const kind = rng() < .58 ? 'kinesin' : 'dynein', [cid, cs] = rng.pick(CARGO[kind].filter(c => t.kind !== 'soma' || c[0] !== 'mito_cargo'));
      const gk = INFO[cid].g, cR = PGEO[gk].boundingSphere.radius * cs;
      const m = { t, kind, cid, cs, cR, s: rng.range(.6, t.P.len - .6), v: (kind === 'kinesin' ? 1 : -1) * t.sign * rng.range(.5, 1.1), phi: rng() * TAU, i: count[kind] = (count[kind] || 0) + 1, ci: count[cid] = (count[cid] || 0) + 1 };
      m.i--; m.ci--; motors.push(m);
    }
  }
  for (const id in count) { const mesh = new THREE.InstancedMesh(PGEO[INFO[id].g], matFor(id), count[id]); mesh.frustumCulled = false; mesh.boundingSphere = new THREE.Sphere(V3(), 1e4); add(mesh, id); meshes[id] = mesh; W.stats.molecules += count[id]; }
  W.stats.motors = motors.length; updateTraffic(0);
}
const _m = new THREE.Matrix4(), _s = V3(), _x = V3(), _z = V3(), _n = V3(), _p = V3(), _q = new THREE.Quaternion(), _b = new THREE.Matrix4();
export function updateTraffic(dt) {
  const seen = {};
  for (const m of motors) {
    const L = m.t.P.len; m.s += m.v * dt * W.timeScale;
    if (m.s > L - .5) m.s = .5; else if (m.s < .5) m.s = L - .5;
    const a = m.t.P.at(m.s);
    _n.copy(a.n).multiplyScalar(Math.cos(m.phi)).addScaledVector(a.b, Math.sin(m.phi)); _z.copy(a.t).multiplyScalar(Math.sign(m.v)); _x.crossVectors(_n, _z);
    _q.setFromRotationMatrix(_b.makeBasis(_x, _n, _z)); _p.copy(a.p).addScaledVector(_n, MT_R);
    meshes[m.kind].setMatrixAt(m.i, _m.compose(_p, _q, _s.set(1, 1, 1)));
    if (!seen[m.kind]) { seen[m.kind] = 1; W.sites[m.kind] = { pos: _p.clone().addScaledVector(_x, .5).addScaledVector(_n, .2), look: _p.clone().addScaledVector(_n, .1) }; }
    _p.addScaledVector(_n, (m.kind === 'kinesin' ? .215 : .17) + m.cR * .92).addScaledVector(_z, -.036);
    if (m.cid === 'mito_cargo') _q.setFromRotationMatrix(_b.makeBasis(_n, _z, _x));
    meshes[m.cid].setMatrixAt(m.ci, _m.compose(_p, _q, _s.set(m.cs, m.cs, m.cs)));
    if (!seen[m.cid] && !['lysosome', 'dcv', 'recycling_endosome', 'rna_granule', 'secretory'].includes(m.cid)) { seen[m.cid] = 1; W.sites[m.cid] = { pos: _p.clone().addScaledVector(_x, Math.max(.6, m.cR * 4)), look: _p.clone() }; }
  }
  for (const id in meshes) meshes[id].instanceMatrix.needsUpdate = true;
}
