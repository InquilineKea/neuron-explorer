import * as THREE from 'three';
import { W, V3, TAU, RNG, Path, add, put, site, tour, solid, soft, membraneMat, qFromY, qBasis, merge, mergeRaw, prep, sheetGeo, somaSurf, ellipsoid, inCone, clamp } from './world.js';

const mitoOuter = [], mitoInner = [];
let mitoCount = 0;
export function mito(pA, pB, r, detailed, rng) {
  const mid = pA.clone().lerp(pB, 0.5).add(rng.dir().multiplyScalar(pA.distanceTo(pB) * 0.06));
  const P = new Path([pA, mid, pB], 0.16), L = P.len;
  const rf = (k) => (s) => { const e = Math.min(s, L - s) / (r * 1.1); return Math.max(0.001, r * k * (e >= 1 ? 1 : Math.sqrt(1 - (1 - e) * (1 - e)))); };
  mitoOuter.push(P.tube(14, 0, L, rf(1))); mitoInner.push(P.tube(12, 0.03, L - 0.03, rf(0.86)));
  W.mitos.push({ a: pA, b: pB, r });
  let side = 1, phi = rng() * TAU;
  for (let s = r * 0.9; s < L - r * 0.9; s += 0.17) {
    const a = P.at(s); phi += 0.5; side = -side;
    const u = a.n.clone().multiplyScalar(Math.cos(phi)).addScaledVector(a.b, Math.sin(phi)), x = a.t.clone().cross(u).normalize();
    const c = a.p.clone().addScaledVector(u, 0.3 * r * side), q = qBasis(x, a.t, u);
    put('cristae', c, q, V3(0.76 * r, 0.03, 0.52 * r));
    if (detailed) {
      for (let j = 0; j < 5; j++) {
        const lx = (j / 4 - 0.5) * 1.3 * 0.76 * r, lz = -side * 0.52 * r * Math.sqrt(Math.max(0, 1 - (lx / (0.76 * r)) ** 2));
        const nrm = V3(lx / (0.76 * r) * 0.5, 0, -side).normalize().applyQuaternion(q);
        put('atp_synthase', c.clone().addScaledVector(x, lx).addScaledVector(u, lz), qFromY(nrm, rng() * TAU));
      }
      for (let j = 0; j < 2; j++) { const sg = rng() < .5 ? 1 : -1; put('respirasome', c.clone().addScaledVector(x, rng.range(-.4, .4) * r).addScaledVector(u, rng.range(-.25, .25) * r).addScaledVector(a.t, sg * 0.016), qFromY(a.t.clone().multiplyScalar(sg), rng() * TAU)); }
      if (rng() < .6) put('cytc', c.clone().addScaledVector(x, rng.range(-.4, .4) * r), rng.quat());
    }
  }
  if (detailed) {
    const am = P.at(L / 2), camP = am.p.clone().addScaledVector(am.t, -0.09).addScaledVector(am.n, 0.05), first = mitoCount === 0;
    const inside = () => { for (;;) { const o = P.off(rng.range(r, L - r), rng() * TAU, rng.range(0, 0.6) * r); if (!first || o.p.distanceTo(camP) > 0.3) return o.p; } };
    for (let i = 0; i < 2; i++) put('mtdna', inside(), rng.quat());
    for (let i = 0; i < 5; i++) put('mitoribosome', inside(), rng.quat(), 0.9);
    for (let i = 0; i < 4; i++) put('hsp60', inside(), rng.quat());
    for (let i = 0; i < 2; i++) put('pdh', inside(), rng.quat());
    for (let i = 0; i < 18; i++) { const o = P.off(rng.range(r, L - r), rng() * TAU, r); put(i < 13 ? 'vdac' : 'tom', o.p, qFromY(o.nrm, rng() * TAU)); }
  }
  if (mitoCount++ === 0) {
    const a = P.at(L / 2);
    site('mito', a.p.clone().addScaledVector(a.n, 1.6), a.p, true, 9); site('cristae', a.p.clone().addScaledVector(a.t, 0.08), a.p.clone().addScaledVector(a.t, 0.6));
    tour('Inside a mitochondrion', a.p.clone().addScaledVector(a.t, -0.09).addScaledVector(a.n, 0.05), a.p.clone().addScaledVector(a.t, 0.5).addScaledVector(a.b, 0.35), 'Cristae studded with ATP synthase turbines and respiratory supercomplexes.');
  }
  return P;
}
export function finishMitos() {
  add(new THREE.Mesh(mergeRaw(mitoOuter), soft(0xff9d5c, 0.34)), 'mito');
  add(new THREE.Mesh(mergeRaw(mitoInner), soft(0xffc38a, 0.16)), 'mito_inner');
}

export function buildOrganelles(rng) {
  const { nuc, soma, nucleolus, Q } = W, NC = nuc.c, occupied = [];
  // ================= nucleus =================
  const envMat = membraneMat(0x9b7bff, { opacity: 0.26 });
  add(new THREE.Mesh(new THREE.SphereGeometry(nuc.r, 72, 48).translate(NC.x, NC.y, NC.z), envMat), 'nuclear_envelope');
  add(new THREE.Mesh(new THREE.SphereGeometry(nuc.r - 0.13, 64, 40).translate(NC.x, NC.y, NC.z), envMat), 'nuclear_envelope');
  const lam = new THREE.LineSegments(new THREE.WireframeGeometry(new THREE.IcosahedronGeometry(nuc.r - 0.2, 6)), new THREE.LineBasicMaterial({ color: 0xc9a6ff, transparent: true, opacity: 0.22 }));
  lam.position.copy(NC); add(lam, 'lamina', false);
  site('lamina', NC.clone().add(V3(0, 0, nuc.r - 1.2)), NC.clone().add(V3(0, 0, nuc.r)));
  const nP = Math.round(280 * Q);
  for (let i = 0; i < nP; i++) {
    const y = 1 - 2 * (i + 0.5) / nP, s = Math.sqrt(1 - y * y), a = i * 2.39996 + rng.range(-.15, .15);
    const d = V3(s * Math.cos(a), y, s * Math.sin(a)); put('npc', NC.clone().addScaledVector(d, nuc.r - 0.065), qFromY(d, rng() * TAU));
  }
  // nucleolus
  { const parts = []; const r2 = RNG(7);
    for (let i = 0; i < 22; i++) { const g = new THREE.IcosahedronGeometry(i ? r2.range(.42, .72) : 1.0, 2); const d = r2.dir().multiplyScalar(i ? r2.range(.45, .95) : 0); g.translate(nucleolus.c.x + d.x, nucleolus.c.y + d.y, nucleolus.c.z + d.z); parts.push(prep(g, i % 5 === 1 ? 0xb39ddb : 0x6a4fb3)); }
    add(new THREE.Mesh(merge(parts), solid(0xffffff, { vertexColors: true, roughness: .95 })), 'nucleolus');
    site('nucleolus', nucleolus.c.clone().add(V3(2.6, .4, 1)), nucleolus.c, true, 8); }
  // chromosome territories
  { const parts = []; const col = new THREE.Color();
    for (let k = 0; k < 14; k++) {
      let p; do { p = NC.clone().add(rng.dir().multiplyScalar(rng.range(1.5, 3.9))); } while (p.distanceTo(nucleolus.c) < nucleolus.r + .3);
      const home = p.clone(), pts = [p.clone()]; let d = rng.dir();
      for (let i = 0; i < 150; i++) {
        d.add(rng.dir().multiplyScalar(0.9)).normalize(); const q = p.clone().addScaledVector(d, 0.33);
        if (q.distanceTo(NC) > nuc.r - 0.45 || q.distanceTo(nucleolus.c) < nucleolus.r + .15 || q.distanceTo(home) > 1.9) { d = home.clone().sub(p).normalize().add(rng.dir().multiplyScalar(.5)).normalize(); continue; }
        p = q; pts.push(p.clone());
      }
      col.setHSL((k * 0.61) % 1, 0.55, 0.62);
      parts.push(prep(new Path(pts, 0.2).tube(5, 0, undefined, () => 0.04), col.getHex()));
    }
    add(new THREE.Mesh(merge(parts), solid(0xffffff, { vertexColors: true, roughness: .7 })), 'chromatin');
    site('chromatin', NC.clone().add(V3(-1.5, -1.5, 2.2)), NC.clone().add(V3(-2.3, -2, 1.2))); }
  for (let i = 0; i < 70 * Q; i++) { const d = rng.dir(); put('heterochromatin', NC.clone().addScaledVector(d, nuc.r - rng.range(.45, .75)), rng.quat(), V3(rng.range(.3, .6), rng.range(.2, .3), rng.range(.3, .6))); }
  for (let i = 0; i < 14; i++) put('heterochromatin', nucleolus.c.clone().addScaledVector(rng.dir(), nucleolus.r + .1), rng.quat(), rng.range(.2, .32));
  site('nuclear_envelope', NC.clone().add(V3(0, 0, nuc.r + 2.5)), NC, 'Nucleus', 22);
  tour('Inside the nucleus', NC.clone().add(V3(-2.6, -1.2, 2.4)), nucleolus.c, 'Chromosome territories, the nucleolus, and nuclear pores overhead.');
  { const d = V3(.3, .5, .8).normalize(); tour('Nuclear pore complexes', NC.clone().addScaledVector(d, nuc.r + 0.9), NC.clone().addScaledVector(d, nuc.r), 'Gateways through the double nuclear envelope.'); }

  // ================= rough ER (Nissl bodies) =================
  const pdirs = [V3(1, -.2, .3), V3(-.8, -.3, .6), V3(-.3, -.5, -1), V3(.7, .1, -.9), V3(0.1, -1, 0.25)].map(v => v.normalize());
  const sheets = [];
  pdirs.forEach((c, pi) => {
    const e1 = V3(0, 1, 0).cross(c).normalize(); if (e1.lengthSq() < .01) e1.set(1, 0, 0); const e2 = c.clone().cross(e1).normalize();
    W.erPatches.push({ dir: c, cos: Math.cos(0.72) });
    for (let l = 0; l < 4; l++) {
      const R = 5.55 + l * 0.52, w1 = rng.range(.42, .62), w2 = rng.range(.42, .62), p1 = rng() * 6, p2 = rng() * 6, o1 = rng.range(-.08, .08), o2 = rng.range(-.08, .08);
      const f = (u, v) => {
        const a = (u - .5) * 2 * w1 + o1, b = (v - .5) * 2 * w2 + o2, d = c.clone().addScaledVector(e1, Math.tan(a)).addScaledVector(e2, Math.tan(b)).normalize();
        return { p: NC.clone().addScaledVector(d, R + 0.11 * Math.sin(7 * u + p1) * Math.cos(6 * v + p2)), n: d };
      };
      sheets.push(sheetGeo(f, 26, 26, 0.16));
      const nR = Math.round(190 * Q);
      for (let i = 0; i < nR * 2; i++) { const sg = i % 2 ? 1 : -1, o = f(rng.range(.04, .96), rng.range(.04, .96)); put('ribosome_er', o.p.addScaledVector(o.n, sg * 0.125), qFromY(o.n.clone().multiplyScalar(sg), rng() * TAU)); }
      for (let i = 0; i < 22 * Q; i++) { const o = f(rng.range(.1, .9), rng.range(.1, .9)); put(['bip', 'pdi', 'calreticulin'][i % 3], o.p.addScaledVector(o.n, rng.range(-.04, .04)), rng.quat()); }
      for (let i = 0; i < 16 * Q; i++) { const sg = i % 2 ? 1 : -1, o = f(rng.range(.06, .94), rng.range(.06, .94)); put(i % 5 < 3 ? 'serca' : (i + l) % 2 ? 'ip3r' : 'ryr', o.p.addScaledVector(o.n, sg * 0.08), qFromY(o.n.clone().multiplyScalar(sg), rng() * TAU)); }
      if (pi === 0 && l === 3) { const o = f(.5, .5); site('rer', o.p.clone().addScaledVector(o.n, 1.6), o.p, 'Rough ER / Nissl body', 12); tour('Rough ER — Nissl body', f(.5, 1.05).p.addScaledVector(o.n, -0.27), f(.5, .5).p.addScaledVector(o.n, -0.27), 'Between two ribosome-studded cisternae.'); }
    }
  });
  add(new THREE.Mesh(mergeRaw(sheets), soft(0x4fd1c5, 0.5)), 'rer');
  const inER = (p) => { const d = p.clone().sub(NC), l = d.length(); if (l > 7.7) return false; d.normalize(); return pdirs.some(c => d.dot(c) > Math.cos(0.8)); };

  // ================= Golgi ribbon =================
  const golgiParts = [], cc = new THREE.Color();
  [V3(.45, 1, .2), V3(-.38, 1, .5), V3(.02, 1, -.55)].forEach((gd, gi) => {
    gd.normalize(); const P0 = NC.clone().addScaledVector(gd, 7.4), q = qFromY(gd, rng() * TAU);
    W.golgi.push({ c: P0, r: 2.0 }); occupied.push({ c: P0, r: 2.2 });
    for (let i = 0; i < 6; i++) {
      const R = 1.55 - 0.09 * Math.abs(i - 2.5) + rng.range(-.05, .05), t = 0.04;
      const prof = [[0.001, -t], [R * .8, -t], [R * .94, -t * 1.9], [R, 0], [R * .94, t * 1.9], [R * .8, t], [0.001, t]].map(p => new THREE.Vector2(p[0], p[1]));
      const g = new THREE.LatheGeometry(prof, 26), pa = g.attributes.position, ph = rng() * 6;
      for (let k = 0; k < pa.count; k++) { const x = pa.getX(k), z = pa.getZ(k); pa.setY(k, pa.getY(k) + 0.1 * (x * x + z * z) + 0.03 * Math.sin(3 * x + ph) * Math.cos(3 * z)); }
      g.translate(0, (i - 2.5) * 0.19, 0); g.applyQuaternion(q); g.translate(P0.x, P0.y, P0.z); g.computeVertexNormals();
      cc.setHex(0xffb347).lerp(new THREE.Color(0xff5fa2), i / 5); golgiParts.push(prep(g, cc.getHex()));
    }
    const L = (x, y, z) => V3(x, y, z).applyQuaternion(q).add(P0);
    for (let i = 0; i < 14; i++) { const a = rng() * TAU, r = rng.range(.2, 1.5); put('copii', L(r * Math.cos(a), -0.75 - rng() * .5, r * Math.sin(a)), rng.quat(), 0.1); }
    for (let i = 0; i < 16; i++) { const a = rng() * TAU; put('copi', L(1.75 * Math.cos(a), rng.range(-.4, .7), 1.75 * Math.sin(a)), rng.quat(), 0.085); }
    for (let i = 0; i < 7; i++) { const a = rng() * TAU, r = rng.range(.2, 1.6); put('secretory', L(r * Math.cos(a), 1.0 + rng() * .7, r * Math.sin(a)), rng.quat(), rng.range(.12, .18)); }
    for (let i = 0; i < 5; i++) { const a = rng() * TAU, r = rng.range(.4, 1.7); put('ccv', L(r * Math.cos(a), 0.95 + rng() * .5, r * Math.sin(a)), rng.quat()); }
    if (gi === 0) { site('golgi', L(3.2, .3, 0), P0, 'Golgi apparatus', 14); tour('Golgi apparatus', L(2.6, .5, .6), P0, 'Stacked cisternae, cis (orange) to trans (pink), with budding vesicles.'); }
  });
  add(new THREE.Mesh(merge(golgiParts), new THREE.MeshStandardMaterial({ vertexColors: true, roughness: .5, transparent: true, opacity: .88, side: THREE.DoubleSide })), 'golgi');

  // ================= centrosome + cilium base =================
  if (W.cilium) {
    const ci = W.cilium, a = ci.at(1.3), bb = a.p;
    const centriole = (c, ax) => {
      const q = qFromY(ax), ex = V3(1, 0, 0).applyQuaternion(q), ez = V3(0, 0, 1).applyQuaternion(q);
      for (let k = 0; k < 9; k++) for (let j = 0; j < 3; j++) { const an = k / 9 * TAU + j * 0.2, R = 0.27 + j * 0.065; put('centriole', c.clone().addScaledVector(ex, R * Math.cos(an)).addScaledVector(ez, R * Math.sin(an)), q, V3(.0375, 1.3, .0375)); }
    };
    centriole(bb, a.t); centriole(bb.clone().addScaledVector(a.t, -1.15).addScaledVector(a.n, .5), a.n);
    for (let i = 0; i < 40; i++) put('gturc', bb.clone().addScaledVector(a.t, -.5).add(rng.dir().multiplyScalar(rng.range(.5, 1.1))), rng.quat());
    occupied.push({ c: bb.clone().addScaledVector(a.t, -.6), r: 1.7 });
    const ax = []; for (let k = 0; k < 9; k++) for (let j = 0; j < 2; j++) ax.push(new Path(ci.offsetPts(k / 9 * TAU + j * 0.22, 0.62 + j * .12, 1.9, ci.len - .4, 1), .5).tube(5, 0, undefined, () => .0375));
    add(new THREE.Mesh(mergeRaw(ax), solid(0xa3e635, { side: THREE.DoubleSide })), 'axoneme');
    site('centriole', bb.clone().addScaledVector(a.n, 2.2).addScaledVector(a.t, -.5), bb, 'Centrosome & basal body', 10);
    site('axoneme', ci.at(ci.len - 2).p.clone().addScaledVector(a.n, 1.5), ci.at(ci.len - 2).p);
    site('cilium', ci.at(ci.len - 1).p.clone().addScaledVector(a.n, 4), ci.at(ci.len - 2).p, 'Primary cilium', 14);
    tour('Centrosome & primary cilium', bb.clone().addScaledVector(a.n, 2.4).addScaledVector(a.t, -1), bb.clone().addScaledVector(a.t, .5), 'Two centrioles; the mother one is the basal body of a sensory cilium.');
  }

  // ================= free-floating organelles =================
  const spot = (rad, rmin = 0) => {
    for (let t = 0; t < 300; t++) {
      const p = V3(rng.range(-1, 1) * soma.r.x, rng.range(-1, 1) * soma.r.y, rng.range(-1, 1) * soma.r.z);
      const sh = 1 - (rad + 0.5) / 11; if (ellipsoid(p) > sh * sh) continue;
      const dn = p.distanceTo(NC); if (dn < Math.max(nuc.r + rad + .35, rmin) || inER(p)) continue;
      if (occupied.some(o => o.c.distanceTo(p) < o.r + rad)) continue;
      return p;
    }
    return null;
  };
  // mitochondria
  for (let i = 0; i < 44; i++) {
    const L = rng.range(2.4, 5), r = rng.range(.36, .5), c = spot(1.0); if (!c) continue;
    let d = rng.dir(); const rad = c.clone().sub(NC).normalize(); d.addScaledVector(rad, -d.dot(rad) * 0.8).normalize();
    const A = c.clone().addScaledVector(d, -L / 2), B = c.clone().addScaledVector(d, L / 2);
    if (ellipsoid(A) > .86 || ellipsoid(B) > .86 || A.distanceTo(NC) < nuc.r + .8 || B.distanceTo(NC) < nuc.r + .8) { i -= 0.5; continue; }
    mito(A, B, r, i < 20 * Q, rng);
    for (let k = 0; k <= 3; k++) occupied.push({ c: A.clone().lerp(B, k / 3), r: r + .25 });
  }
  // lysosomes
  for (let i = 0; i < 26; i++) {
    const r = rng.range(.45, .8), c = spot(r); if (!c) continue; occupied.push({ c, r });
    put('lysosome', c, rng.quat(), r, 'sph');
    for (let k = 0; k < 5; k++) put('lipofuscin', c.clone().add(rng.dir().multiplyScalar(r * .45 * rng())), rng.quat(), r * rng.range(.2, .38));
    for (let k = 0; k < 10; k++) { const d = rng.dir(); put('vatpase', c.clone().addScaledVector(d, r), qFromY(d, rng() * TAU)); }
    for (let k = 0; k < 14; k++) { const d = rng.dir(); put('lamp1', c.clone().addScaledVector(d, r), qFromY(d, rng() * TAU)); }
    for (let k = 0; k < 2; k++) { const d = rng.dir(); put('mtorc1', c.clone().addScaledVector(d, r + .01), qFromY(d, rng() * TAU)); }
    if (i === 0) { site('lysosome', c.clone().add(V3(r + 1.4, .3, 0)), c, true, 8); tour('Lysosome', c.clone().add(V3(r + 0.9, .2, .3)), c, 'Acidic recycling centre with V-ATPase proton pumps and mTORC1 on its surface.'); }
  }
  for (let i = 0; i < 8; i++) { const r = rng.range(.55, .75), c = spot(r); if (!c) continue; occupied.push({ c, r }); put('mvb', c, rng.quat(), r, 'sph'); for (let k = 0; k < 14; k++) put('ilv', c.clone().add(rng.dir().multiplyScalar(r * .75 * Math.cbrt(rng()))), rng.quat(), .085); if (!i) site('mvb', c.clone().add(V3(r + 1.2, 0, 0)), c, true, 7); }
  const tub = [];
  for (let i = 0; i < 12; i++) {
    const r = rng.range(.35, .5), c = spot(r + .3); if (!c) continue; occupied.push({ c, r: r + .3 }); put('early_endosome', c, rng.quat(), r, 'sph');
    for (let k = 0; k < 2; k++) { const d = rng.dir(); tub.push(new Path([c.clone().addScaledVector(d, r * .8), c.clone().addScaledVector(d, r + .35).add(rng.dir().multiplyScalar(.15)), c.clone().addScaledVector(d, r + .8).add(rng.dir().multiplyScalar(.3))], .12).tube(7, 0, undefined, (s) => .07)); }
    if (!i) site('early_endosome', c.clone().add(V3(r + 1.1, 0, 0)), c, true, 7);
  }
  add(new THREE.Mesh(mergeRaw(tub), soft(0x74c0fc, .5)), 'early_endosome');
  for (let i = 0; i < 24; i++) { const r = rng.range(.28, .42), c = spot(r); if (!c) continue; occupied.push({ c, r }); put('peroxisome', c, rng.quat(), r, 'sph'); put('peroxisome', c, rng.quat(), V3(r * .35, r * .5, r * .35), 'cyl'); if (!i) site('peroxisome', c.clone().add(V3(r + .9, 0, 0)), c, true, 6); }
  for (let i = 0; i < 3; i++) {
    const r = .85, c = spot(r); if (!c) continue; occupied.push({ c, r }); put('autophagosome', c, rng.quat(), r, 'sph'); put('autophagosome', c, rng.quat(), r * .9, 'sph');
    put('mito_cargo', c.clone().add(V3(.1, 0, 0)), rng.quat(), .38); for (let k = 0; k < 8; k++) put('polysome', c.clone().add(rng.dir().multiplyScalar(.5)), rng.quat());
    if (!i) site('autophagosome', c.clone().add(V3(r + 1.3, 0, 0)), c, true, 7);
  }
  for (let i = 0; i < 6; i++) { const r = rng.range(.3, .55), c = spot(r); if (!c) continue; occupied.push({ c, r }); put('lipid_droplet', c, rng.quat(), r, 'sph'); if (!i) site('lipid_droplet', c.clone().add(V3(r + 1, 0, 0)), c, true, 6); }
  for (let i = 0; i < 5; i++) { const r = rng.range(.5, .75), c = spot(r); if (!c) continue; occupied.push({ c, r }); put('lipofuscin', c, rng.quat(), V3(r, r * .8, r * .9)); if (!i) site('lipofuscin', c.clone().add(V3(r + 1.1, 0, 0)), c, true, 6); }
  for (let i = 0; i < 6; i++) { const c = spot(.3); if (!c) continue; put('rna_granule', c, rng.quat(), rng.range(.2, .3)); }
  // free polyribosomes with their mRNA
  const mr = [];
  for (let i = 0; i < 70 * Q; i++) {
    const c = spot(.3); if (!c) continue; const q = rng.quat(), n = 5 + Math.floor(rng() * 4), pts = [];
    for (let k = 0; k < n; k++) { const a = k * 1.05, p = V3(Math.cos(a) * .13, k * .035 - n * .0175, Math.sin(a) * .13).applyQuaternion(q).add(c); pts.push(p); put('polysome', p, rng.quat()); }
    mr.push(new Path(pts, .05).tube(4, 0, undefined, () => .006));
    if (!i) site('polysome', c.clone().add(V3(.7, .1, .2)), c);
  }
  add(new THREE.Mesh(mergeRaw(mr), solid(0xff7b9c, { side: THREE.DoubleSide })), 'mrna');
  site('mrna', W.sites.polysome.pos, W.sites.polysome.look);

  // ================= smooth ER network =================
  { const nodes = [], tubes = [];
    for (let i = 0; i < 110; i++) { const d = rng.dir(), k = rng.range(.74, .93); const p = V3(d.x * soma.r.x * k, d.y * soma.r.y * k, d.z * soma.r.z * k); if (p.distanceTo(NC) > 8.2) nodes.push(p); }
    nodes.forEach((p, i) => {
      const near = nodes.map((q, j) => [p.distanceToSquared(q), j]).filter(x => x[1] > i).sort((a, b) => a[0] - b[0]).slice(0, 2);
      for (const [d2, j] of near) { if (d2 > 30) continue; const q = nodes[j], m = p.clone().lerp(q, .5).add(rng.dir().multiplyScalar(.4)); tubes.push(new Path([p, m, q], .3).tube(7, 0, undefined, () => .09)); }
    });
    W.serTubes = tubes;
    if (nodes.length) site('ser', nodes[0].clone().multiplyScalar(.85), nodes[0], 'Smooth ER', 8);
  }

  // ================= soma cytoskeleton =================
  W.somaMT = [];
  for (let i = 0; i < 34; i++) {
    const d = rng.dir(), d0 = d.clone().add(rng.dir().multiplyScalar(.35)).normalize(), e = somaSurf(d).p.multiplyScalar(.9);
    const s0 = NC.clone().addScaledVector(d0, 5.6), m = s0.clone().lerp(e, .5).add(rng.dir().multiplyScalar(.6));
    if (m.distanceTo(NC) < nuc.r + .4) continue;
    W.somaMT.push([s0, m, e]);
  }
  for (let i = 0; i < 2400 * Q; i++) {
    const o = somaSurf(rng.dir()), p = o.p.addScaledVector(o.n, -rng.range(.06, .32));
    const t = rng.dir(); t.addScaledVector(o.n, -t.dot(o.n)).normalize();
    put('actin_f', p, qFromY(t), V3(.0105, rng.range(.4, 1.1), .0105));
  }
  { const nf = [];
    for (let i = 0; i < 16; i++) {
      const pts = []; let d = rng.dir(), p = NC.clone().addScaledVector(d, rng.range(5.8, 8.5));
      for (let k = 0; k < 9; k++) { pts.push(p.clone()); const tang = rng.dir(); const rad = p.clone().sub(NC).normalize(); tang.addScaledVector(rad, -tang.dot(rad)).normalize(); p = p.clone().addScaledVector(tang, 1.6); if (ellipsoid(p) > .8) break; }
      if (pts.length > 2) nf.push(new Path(pts, .4).tube(4, 0, undefined, () => .015));
    }
    W.somaNF = nf; }

  // ================= plasma-membrane proteins on the soma =================
  const roots = W.somaRoots || [];
  const kinds = [['nka', 420], ['kv', 200], ['k2p', 160], ['nav', 60], ['cav1', 80], ['pmca', 120], ['ncx', 80], ['glut3', 140], ['gpcr', 120], ['trkb', 60], ['integrin', 70], ['ncam', 90]];
  for (const [id, n] of kinds) for (let i = 0; i < n * Q; i++) { const o = somaSurf(rng.dir()); if (roots.some(s => inCone(o.p, s))) continue; put(id, o.p, qFromY(o.n, rng() * TAU)); }

  tour('Soma overview', V3(6.5, 5.5, 7.2), NC, 'Inside the cell body: nucleus, Nissl bodies, Golgi, mitochondria and the cytoskeleton.');
}
