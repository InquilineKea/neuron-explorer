// Life at low Reynolds number (Purcell 1977; Berg, "Random Walks in Biology").
// For a protein in cytoplasm Re ~ 1e-8: inertia is irrelevant, momentum is lost within ~picoseconds, so the
// motion is overdamped Langevin dynamics with no velocity state at all:
//     dx = sqrt(2 D_t dt) ξ          D_t = kT / (6π η r)   (Stokes–Einstein, with the size-dependent crowding of rheology.js)
//     dθ = sqrt(2 D_r dt) ξ          D_r = kT / (8π η r³) = 3 D_t / (4 r²)
// Small proteins therefore dart and tumble, ribosomes creep and turn slowly, and nothing ever coasts.
// Time is slowed by 1/TS so the motion is watchable.
import * as THREE from 'three';
import { diffusion } from './rheology.js';
import { NM } from './proteins.js';

export const TS = 4e-7;            // simulated seconds per real second (≈ 2.5 million × slow motion)
const UM = NM * 1000;              // model units per µm at the molecular scale
export const gauss = () => (Math.random() + Math.random() + Math.random() - 1.5) * 2; // ≈ N(0,1)
// rms step (model units) and rms rotation (rad) per axis for a particle of radius rNm over real time dt
export function steps(rNm, R, dt) {
  const D = diffusion(rNm, R).d, ds = dt * TS, r = rNm / 1000;
  return { x: Math.sqrt(2 * D * ds) * UM, th: Math.min(1.2, Math.sqrt(2 * (3 * D / (4 * r * r)) * ds)) };
}
const _dq = new THREE.Quaternion();
export function tumble(q, th) { _dq.set(gauss() * th * .5, gauss() * th * .5, gauss() * th * .5, 1).normalize(); q.premultiply(_dq); }

/* mRNA: bead-spring (Rouse) chains. Each bead takes its own Brownian step, then the bonds are restored;
   ribosomes are heavy beads on the chain (a polysome). The chain's centre of mass then diffuses ~1/N as fast
   as one bead, as it should. In the nucleus the chains are bare transcripts without ribosomes. */
const NB = 44, BOND = 7 * NM, RB = 2.6, RRIB = 13;
let chains = [], beads, ribos, tips, nRib = 0, visibleChains=[];
const _m = new THREE.Matrix4(), _p = new THREE.Vector3(), _s = new THREE.Vector3(), _q = new THREE.Quaternion(), _c = new THREE.Color();
export function buildMRNA(scene, nChains, BOX, riboGeo, riboMat, pickList) {
  const ico = new THREE.IcosahedronGeometry(1, 1);
  beads = new THREE.InstancedMesh(ico, new THREE.MeshStandardMaterial({ roughness: .7, metalness: 0, envMapIntensity: .4 }), nChains * NB);
  ribos = new THREE.InstancedMesh(riboGeo, riboMat, nChains * 6);
  for (const m of [beads, ribos]) { m.frustumCulled = false; m.userData.id = m === beads ? 'mrna' : 'polysome'; m.visible = false; scene.add(m); pickList.push(m); }
  for (let c = 0; c < nChains; c++) {
    const x = new Float32Array(NB * 3), o = [Math.random() * BOX, Math.random() * BOX, Math.random() * BOX], d = new THREE.Vector3();
    for (let i = 0; i < NB; i++) { if (i) { d.randomDirection().multiplyScalar(BOND); x[i * 3] = x[i * 3 - 3] + d.x; x[i * 3 + 1] = x[i * 3 - 2] + d.y; x[i * 3 + 2] = x[i * 3 - 1] + d.z; } else x.set(o); }
    const rib = []; if (Math.random() < .75) for (let i = 5 + Math.floor(Math.random() * 4); i < NB - 6; i += 7 + Math.floor(Math.random() * 4)) rib.push({ i, q: new THREE.Quaternion().random() });
    chains.push({ x, rib, isRib: (() => { const a = new Uint8Array(NB); rib.forEach(r => a[r.i] = 1); return a; })(), gene: null, hue: Math.random() });
  }
  beads.userData.chains = chains; beads.userData.NB = NB;
}
export const chainOf = (instanceId) => visibleChains[instanceId];
export function setGenes(fn) { for (const c of chains) if (!c.gene) { c.gene = fn(); if (c.gene) { let h = 0; for (const ch of c.gene) h = (h * 31 + ch.charCodeAt(0)) % 360; c.hue = h / 360; } } }

export function updateMRNA(dt, R, lvl, cam, BOX, keep) {
  const on = lvl > 0; beads.visible = on; ribos.visible = on && lvl === 1; if (!on) return;
  const sb = steps(RB, R, dt), sr = steps(RRIB, R, dt), wB = 1, wR = sb.x>0?(sr.x * sr.x) / (sb.x * sb.x):1; // mobilities
  let nb = 0; nRib = 0;visibleChains=[];
  const wrap = (v, c) => { let d = (v - c + BOX / 2) % BOX; if (d < 0) d += BOX; return c + d - BOX / 2; };
  for (const ch of chains) {
    const x = ch.x, ir = ch.isRib, poly = lvl === 1;
    for (let i = 0; i < NB; i++) { const s = poly && ir[i] ? sr.x : sb.x; x[i * 3] += gauss() * s; x[i * 3 + 1] += gauss() * s; x[i * 3 + 2] += gauss() * s; }
    for (let it = 0; it < 6; it++) {
      for (let i = 0; i < NB - 1; i++) {
        const a = i * 3, b = a + 3, dx = x[b] - x[a], dy = x[b + 1] - x[a + 1], dz = x[b + 2] - x[a + 2], l = Math.hypot(dx, dy, dz) || 1e-9;
        const wa = poly && ir[i] ? wR : wB, wb = poly && ir[i + 1] ? wR : wB, k = (l - BOND) / l / (wa + wb);
        x[a] += dx * k * wa; x[a + 1] += dy * k * wa; x[a + 2] += dz * k * wa; x[b] -= dx * k * wb; x[b + 1] -= dy * k * wb; x[b + 2] -= dz * k * wb;
      }
      // excluded volume: ribosomes push neighbouring ribosomes and RNA away
      if (poly) for (const r of ch.rib) { const a = r.i * 3; for (let j = 0; j < NB; j++) { if (j === r.i) continue; const b = j * 3, dx = x[b] - x[a], dy = x[b + 1] - x[a + 1], dz = x[b + 2] - x[a + 2], l = Math.hypot(dx, dy, dz) || 1e-9, min = (ir[j] ? 2 * RRIB : Math.abs(j - r.i) < 2 ? 0 : RRIB + RB) * NM; if (l < min) { const k = (min - l) / l * (ir[j] ? .5 : 1); x[b] += dx * k; x[b + 1] += dy * k; x[b + 2] += dz * k; } } }
    }
    // keep the stored coordinates near the periodic box
    if (Math.abs(x[0]) > 50 * BOX) { const sx = Math.round(x[0] / BOX) * BOX; for (let i = 0; i < NB; i++) x[i * 3] -= sx; }
    const mid = (NB >> 1) * 3, ox = wrap(x[mid], cam.x) - x[mid], oy = wrap(x[mid + 1], cam.y) - x[mid + 1], oz = wrap(x[mid + 2], cam.z) - x[mid + 2];
    _p.set(x[mid] + ox, x[mid + 1] + oy, x[mid + 2] + oz); const d = _p.distanceTo(cam);
    const sc = Math.min(1, Math.max(0, (BOX / 2 - d) / .12)) * Math.min(1, Math.max(0, (d - .1) / .1));
    if (sc <= 0 || !keep(_p)) continue;
    for (let i = 0; i < NB; i++) {
      if (poly && ir[i]) continue;
      // 5' cap end pale, coding region gene-coloured, poly(A) tail (with PABP) warm
      const f = i / (NB - 1); if (f > .86) _c.setHSL(.09, .55, .62); else if (f < .04) _c.setHSL(0, 0, .92); else _c.setHSL(ch.hue, lvl === 2 ? .25 : .45, .6);
      const r = (f > .86 ? 4.2 : 3.2) * NM * sc; // drawn a little fatter than a real 2 nm strand so it reads
      _m.makeScale(r, r, r).setPosition(x[i * 3] + ox, x[i * 3 + 1] + oy, x[i * 3 + 2] + oz); beads.setMatrixAt(nb, _m);visibleChains[nb]=ch;beads.setColorAt(nb++, _c);
    }
    if (poly) for (const r of ch.rib) { tumble(r.q, sr.th); _m.compose(_p.set(x[r.i * 3] + ox, x[r.i * 3 + 1] + oy, x[r.i * 3 + 2] + oz), r.q, _s.set(sc, sc, sc)); ribos.setMatrixAt(nRib++, _m); }
  }
  beads.count = nb; beads.instanceMatrix.needsUpdate = true; if (beads.instanceColor) beads.instanceColor.needsUpdate = true;
  ribos.count = nRib; ribos.instanceMatrix.needsUpdate = true;
}
