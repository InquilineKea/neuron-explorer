// Electrical layer: runs the cable model (cable.js), paints the membrane potential onto the cell,
// shows the ionic currents as moving ions, and draws an oscilloscope.
// Ion positions and counts are illustrative (one dot stands for a very large number of ions);
// which ion moves where and when follows the simulated currents.
import * as THREE from 'three';
import { W, TAU, somaSurf, site, tour } from './world.js';
import { Cable, ENa, EK, VREST } from './cable.js';

export const SLOW = 2.2; // simulated ms per real second
let C, pts, P, N, cv, cx, hist = [], hi = 0, lastFire = -1e9, auto = true, dends = [], spikeN = 0, up = false, vel = null, tA = null;
const HN = 300, HDT = .05; // 300 samples at exactly 0.05 ms; elapsed span 14.95 ms
let pendingMs = 0;
const COL = { na: [1, .78, .25], k: [.55, .5, 1], ax: [.6, 1, .95], ca: [.3, 1, .6] };
const v01 = (v) => Math.max(0, Math.min(1, (v + 90) / 140));

function dot() { const c = document.createElement('canvas'); c.width = c.height = 32; const g = c.getContext('2d'), r = g.createRadialGradient(16, 16, 0, 16, 16, 16); r.addColorStop(0, '#fff'); r.addColorStop(.35, 'rgba(255,255,255,.75)'); r.addColorStop(1, 'rgba(255,255,255,0)'); g.fillStyle = r; g.fillRect(0, 0, 32, 32); return new THREE.CanvasTexture(c); }

export function buildSpike(scene, Q) {
  const ax = W.axon;
  C = new Cable({ dendLen: 70, axonLen: ax.len, ais: ax.ais, internodes: ax.internodes });
  dends = W.neurites.filter(p => p.kind !== 'axon' && p.kind !== 'cilium' && p.len > 6);
  N = Math.round(2600 * Math.min(1.5, Math.max(.5, Q)));
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(N * 3).fill(1e5), 3)); g.setAttribute('color', new THREE.BufferAttribute(new Float32Array(N * 3), 3));
  pts = new THREE.Points(g, new THREE.PointsMaterial({ size: .075, map: dot(), vertexColors: true, transparent: true, depthWrite: false, blending: THREE.AdditiveBlending, sizeAttenuation: true }));
  pts.frustumCulled = false; pts.renderOrder = 5; scene.add(pts);
  P = Array.from({ length: N }, () => ({ life: 0, a: new THREE.Vector3(), b: new THREE.Vector3(), c: COL.na, T: 1 }));
  for (let i = 0; i < HN; i++) hist.push(null);
  { const a = ax.path.at(13); site('ion_na', a.p.clone().addScaledVector(a.n, 1.5), a.p, 'Na⁺ / K⁺ currents (fire a spike)', 14); W.sites.ion_k = W.sites.ion_na; W.sites.ion_axial = W.sites.ion_na; W.sites.vm = W.sites.ion_na;
    tour('The action potential', a.p.clone().addScaledVector(a.n, 2.6).addScaledVector(a.t, -1.5), ax.path.at(15).p, 'A Hodgkin–Huxley cable model runs live. Orange membrane = depolarised. Yellow dots: Na⁺ rushing in through Nav channels; violet: K⁺ leaving through Kv channels; cyan: the axial current that carries the depolarisation forward. The carriers are ions, not electrons.'); }
  cv = document.getElementById('scope'); cx = cv.getContext('2d');
  const button = document.createElement('button');
  button.type = 'button'; button.textContent = 'Download sampled traces (CSV)';
  button.title = 'Four probe voltages, AIS currents and gate states; numeric model samples, not recorded physiology';
  button.style.cssText = 'font:inherit;color:#b8edfb;background:#172841;border:1px solid #38536b;border-radius:5px;padding:5px 8px;margin:4px 0;cursor:pointer';
  button.addEventListener('click', exportScope);
  document.getElementById('scopeTxt').after(button);
  C.step(2);
  const pre = +new URLSearchParams(location.search).get('ap'); // ?ap=3.5 starts 3.5 ms into a spike (for screenshots)
  if (pre > 0) { fire(); lastFire = performance.now() + 1e7; advance(pre); }
}
export function fire() { if (!C) return; if (W.DA) C.pulse(160, 1); else C.synapse(60); lastFire = performance.now(); tA = null; vel = null; }
export const setAuto = (v) => { auto = v; };

function spawn(p, rng) {
  // choose a compartment; accept in proportion to the current through it
  const i = Math.floor(rng() * C.N), ty = C.type[i], ina = -C.INa[i], ik = C.IK[i], iax = i < C.N - 1 ? C.Iax[i] : 0, isyn = C.Isyn[i];
  const u = rng(); let kind = null;
  if (u < ina / 500) kind = 'na'; else if (u < ina / 500 + ik / 400) kind = 'k'; else if (isyn > 0 && rng() < isyn / 40) kind = 'syn'; else if (rng() < Math.abs(iax) / 2500) kind = 'ax';
  if (!kind) return;
  let path, s;
  if (ty === 'soma') {
    const d = new THREE.Vector3(rng() - .5, rng() - .5, rng() - .5).normalize(), o = somaSurf(d);
    if (kind === 'ax') return;
    const out = o.p.clone().addScaledVector(d, .7), inn = o.p.clone().addScaledVector(d, -.9);
    if (kind === 'k') { p.a.copy(inn); p.b.copy(out); p.c = COL.k; } else { p.a.copy(out); p.b.copy(inn); p.c = COL.na; }
    p.life = p.T = .5 + rng() * .3; return;
  }
  if (i > C.nd) { path = W.axon.path; s = (i - C.nd - 1 + rng()) * C.dxA; }
  else { const dist = (C.nd - 1 - i + rng()) * C.dxD; const c = dends.filter(D => dist >= (D.d0 || 0) + (D.s0 || D.sx || 0) && dist <= (D.d0 || 0) + D.len); if (!c.length) return; path = c[Math.floor(rng() * c.length)]; s = dist - (path.d0 || 0); }
  if (s < (path.sx || 0) || s > path.len) return;
  const ang = rng() * TAU;
  if (kind === 'ax') { const dir = Math.sign(iax) * (i > C.nd ? 1 : -1), r = -rng() * .7; p.a.copy(path.off(s, ang, r).p); p.b.copy(path.off(Math.max(0, Math.min(path.len, s + dir * 1.6)), ang, r).p); p.c = COL.ax; p.life = p.T = .45; return; }
  const o = path.off(s, ang, -1), out = o.p.clone().addScaledVector(o.nrm, .22 + .3 * o.r), inn = o.p.clone().addScaledVector(o.nrm, -Math.min(.6, o.r * .75));
  if (kind === 'k') { p.a.copy(inn); p.b.copy(out); p.c = COL.k; } else { p.a.copy(out); p.b.copy(inn); p.c = kind === 'syn' ? COL.ca : COL.na; }
  p.life = p.T = .4 + rng() * .3;
}

export function updateSpike(dt, visible) {
  if (!C) return;
  const now = performance.now();
  if (auto && now - lastFire > (W.DA ? 5200 : 6500)) fire();
  // integrate, sampling the probes every HDT ms
  advance(dt * SLOW); const pr = probes();
  // voltage texture
  const d = W.vTex.image.data;
  for (let x = 0; x < 256; x++) { d[x * 4] = v01(C.V[C.axonI((x + .5) / 256 * W.axon.len)]) * 255; d[(256 + x) * 4] = v01(C.V[C.dendI((x + .5) / 256 * 70)]) * 255; }
  W.vTex.needsUpdate = true; W.vSoma.value = v01(C.V[C.iS]);
  // ions
  const pos = pts.geometry.attributes.position, col = pts.geometry.attributes.color, pa = pos.array, ca = col.array; let budget = 400;
  for (let i = 0; i < N; i++) {
    const p = P[i];
    if (p.life <= 0) { if (budget-- > 0) spawn(p, Math.random); if (p.life <= 0) { pa[i * 3 + 1] = 1e5; continue; } }
    p.life -= dt; const k = 1 - Math.max(0, p.life) / p.T, f = Math.sin(Math.PI * Math.min(1, k)) * .9;
    pa[i * 3] = p.a.x + (p.b.x - p.a.x) * k; pa[i * 3 + 1] = p.a.y + (p.b.y - p.a.y) * k; pa[i * 3 + 2] = p.a.z + (p.b.z - p.a.z) * k;
    ca[i * 3] = p.c[0] * f; ca[i * 3 + 1] = p.c[1] * f; ca[i * 3 + 2] = p.c[2] * f;
  }
  pos.needsUpdate = col.needsUpdate = true;
  if (visible) draw(pr);
}

// Frame rates must not determine the sample interval or the integration
// duration. Consume only full observation bins and carry the remainder to
// the next frame. Cable.step uses its existing 0.0005 ms internal timestep.
function advance(ms) {
  if (!Number.isFinite(ms) || ms <= 0) return;
  pendingMs += ms;
  const pr = probes();
  while (pendingMs + 1e-10 >= HDT) {
    pendingMs = Math.max(0, pendingMs - HDT);
    const t0 = C.t, vA = C.V[pr[2].i], vEnd = C.V[pr[3].i];
    C.step(HDT);
    const iA = pr[2].i;
    hist[hi] = { t: C.t, v: pr.map(p => C.V[p.i]), na: C.INa[iA], k: C.IK[iA], m: C.m[iA], h: C.h[iA], n: C.n[iA] }; hi = (hi + 1) % HN;
    const vs = C.V[C.iS]; if (!up && vs > -10) { up = true; spikeN++; } if (up && vs < -45) up = false;
    // Crossing estimates use actual adjacent observed times; reject a distal
    // threshold event that precedes the measured AIS event.
    const crossing = (before, after) => before <= -20 && after > -20
      ? t0 + (C.t - t0) * (-20 - before) / (after - before) : null;
    const ta = crossing(vA, C.V[iA]), tb = crossing(vEnd, C.V[pr[3].i]);
    if (tA === null && ta !== null) tA = ta;
    if (vel === null && tb !== null && tA !== null && tb >= tA) vel = tb - tA;
  }
}
function scopeRows() {
  return Array.from({length: HN}, (_, k) => hist[(hi + k) % HN]).filter(Boolean);
}
function exportScope() {
  const samples = scopeRows();
  if (!samples.length) return;
  const header = 'time_ms,cell_template,dendrite_mV,soma_mV,AIS_mV,axon_end_mV,AIS_INa_uA_cm2,AIS_IK_uA_cm2,AIS_m,AIS_h,AIS_n';
  const body = [header, ...samples.map(e => [e.t, W.DA ? 'SNc dopamine' : 'cortical pyramidal', ...e.v, e.na, e.k, e.m, e.h, e.n].join(','))].join('\r\n');
  const link = document.createElement('a');
  const url = URL.createObjectURL(new Blob([body], {type:'text/csv'}));
  link.href = url; link.download = 'neuron-explorer-HH-trace-' + C.t.toFixed(2) + 'ms.csv'; link.click();
  setTimeout(() => URL.revokeObjectURL(url), 5000);
}

function probes() { return [{ i: C.synI, n: 'dendrite', c: '#4ade80' }, { i: C.iS, n: 'soma', c: '#60a5fa' }, { i: C.axonI(14), n: 'initial segment', c: '#fbbf24' }, { i: C.axonI(W.axon.len - 6), n: 'axon end', c: '#f472b6' }]; }

function draw(pr) {
  const w = cv.width, h = cv.height, g = cx; g.clearRect(0, 0, w, h); g.font = '10px system-ui'; g.lineWidth = 1.3;
  const plot = (y0, hh, lo, hi2, get, color) => { g.strokeStyle = color; g.beginPath(); let st = false; for (let k = 0; k < HN; k++) { const e = hist[(hi + k) % HN]; if (!e) continue; const x = 30 + k / (HN - 1) * (w - 36), y = y0 + hh - (Math.max(lo, Math.min(hi2, get(e))) - lo) / (hi2 - lo) * hh; st ? g.lineTo(x, y) : g.moveTo(x, y); st = true; } g.stroke(); };
  const frame = (y0, hh, title, ticks, lo, hi2) => { g.fillStyle = 'rgba(255,255,255,.03)'; g.fillRect(30, y0, w - 36, hh); g.fillStyle = '#7f95c4'; g.fillText(title, 32, y0 + 10); g.strokeStyle = 'rgba(255,255,255,.08)'; g.lineWidth = 1; for (const t of ticks) { const y = y0 + hh - (t - lo) / (hi2 - lo) * hh; g.beginPath(); g.moveTo(30, y); g.lineTo(w - 6, y); g.stroke(); g.fillText(t, 4, y + 3); } g.lineWidth = 1.3; };
  // 1: membrane potential at four sites
  frame(2, 92, 'V (mV) · last 15 ms', [-65, 0, 40], -85, 55);
  pr.forEach((p, j) => plot(2, 92, -85, 55, e => e.v[j], p.c));
  let lx = 150; pr.forEach((p,j) => { if(j===2) lx=150; g.fillStyle = p.c; g.fillText(p.n, lx, j<2?12:23); lx += g.measureText(p.n).width + 8; });
  // 2: currents at the initial segment
  let mx = 50; for (const e of hist) if (e) mx = Math.max(mx, Math.abs(e.na), Math.abs(e.k));
  frame(100, 62, `AIS currents ±${mx.toFixed(0)} µA/cm²`, [0], -1, 1);
  plot(100, 62, -1, 1, e => e.na / mx, '#fbbf24'); plot(100, 62, -1, 1, e => e.k / mx, '#a78bfa');
  g.fillStyle = '#fbbf24'; g.fillText('I_Na (inward)', 190, 110); g.fillStyle = '#a78bfa'; g.fillText('I_K (outward)', 262, 110);
  // 3: gates
  frame(168, 46, 'gates', [0, 1], 0, 1);
  plot(168, 46, 0, 1, e => e.m, '#fbbf24'); plot(168, 46, 0, 1, e => e.h, '#f87171'); plot(168, 46, 0, 1, e => e.n, '#a78bfa');
  g.fillStyle = '#fbbf24'; g.fillText('m', 70, 178); g.fillStyle = '#f87171'; g.fillText('h', 84, 178); g.fillStyle = '#a78bfa'; g.fillText('n', 96, 178);
  // 4: V along the cell right now
  const y0 = 220, hh = 70; frame(y0, hh, 'V along the cell now: dendrite tip → soma → axon end', [-65, 0], -85, 55);
  const X = (i) => 30 + i / (C.N - 1) * (w - 36);
  for (let i = 0; i < C.N; i++) { const t = C.type[i]; if (t === 'myelin' || t === 'soma' || t === 'ais') { g.fillStyle = t === 'myelin' ? 'rgba(245,230,184,.13)' : t === 'soma' ? 'rgba(96,165,250,.3)' : 'rgba(251,191,36,.16)'; g.fillRect(X(i) - 1, y0 + 12, X(1) - X(0) + 1.5, hh - 12); } }
  g.strokeStyle = '#fff'; g.beginPath(); for (let i = 0; i < C.N; i++) { const y = y0 + hh - (Math.max(-85, Math.min(55, C.V[i])) + 85) / 140 * hh; i ? g.lineTo(X(i), y) : g.moveTo(X(i), y); } g.stroke();
  const el = document.getElementById('scopeTxt');
  if (el && (draw.k = (draw.k || 0) + 1) % 10 === 0) { const rows=scopeRows(); el.textContent = `t = ${C.t.toFixed(1)} ms · soma ${C.V[C.iS].toFixed(0)} mV · ${spikeN} spikes · ${rows.length} samples (${rows.length > 1 ? (rows.at(-1).t - rows[0].t).toFixed(2) : '0'} ms span)` + (vel !== null ? ` · AIS → axon end: ${vel.toFixed(2)} ms (−20 mV crossings, model geometry)` : ''); }
}
export const spikeState = () => ({ t: C.t, vs: C.V[C.iS], spikeN, vel, E: { ENa, EK, VREST } });
