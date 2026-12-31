import * as THREE from 'three';
import { W, V3, TAU, RNG, clamp, smooth, setGeos, finishInstances, updateLOD, locate, ellipsoid, segDist, matFor, add, soft, solid, group } from './world.js';
import { INFO, CAT, CELLS } from './data.js';
import { PGEO, NM, loadStructures, STRUCT } from './proteins.js';
import { EffectComposer } from 'three/addons/postprocessing/EffectComposer.js';
import { UnrealBloomPass } from 'three/addons/postprocessing/UnrealBloomPass.js';
import { OutputPass } from 'three/addons/postprocessing/OutputPass.js';
import { ShaderPass } from 'three/addons/postprocessing/ShaderPass.js';
import { FXAAShader } from 'three/addons/shaders/FXAAShader.js';
import { N8AOPass } from 'n8ao';
import { RHEO, rheoFor, rheoCard, rheoPanel } from './rheology.js?v=20261231';
import { buildExtras, updateExtras } from './extras.js';
import { buildMore } from './dopamine.js';
import { initProteome, protCard } from './proteome.js';
import { initMol, openMol } from './molview.js';
import { steps, gauss, tumble, buildMRNA, updateMRNA, setGenes, chainOf } from './brownian.js?v=20261231';
import { buildSpike, updateSpike, fire, setAuto } from './spike.js?v=neuron-repair-20261231';
import { initAtlas, cardExtra, selectGene, showGhost, randomGene } from './atlas.js';
import { buildOrganelles, finishMitos } from './organelles.js';
import { buildMorphology, buildNeurites, buildTraffic, updateTraffic, MT_R } from './neuron.js';

const $ = (id) => document.getElementById(id);
const url = new URLSearchParams(location.search);
W.Q = clamp(parseFloat(url.get('q') || localStorage.getItem('neQ') || '0.4') || .4, 0.25, 1);
$('qual').value = String([0.4, 0.7, 1].reduce((a, b) => Math.abs(b - W.Q) < Math.abs(a - W.Q) ? b : a));

// ---------------------------------------------------------------- renderer
const canvas = $('c');
const renderer = new THREE.WebGLRenderer({ canvas, antialias: false, logarithmicDepthBuffer: true, powerPreference: 'high-performance' });
const PR = Math.min(devicePixelRatio, 1.25); renderer.setPixelRatio(PR);
renderer.toneMapping = THREE.ACESFilmicToneMapping; renderer.toneMappingExposure = 1.05;
const scene = W.scene = new THREE.Scene(); const BG = new THREE.Color(0x060a1a);
scene.background = BG; scene.fog = new THREE.FogExp2(BG.getHex(), 0.006);
const camera = new THREE.PerspectiveCamera(62, 1, 0.004, 900); camera.rotation.order = 'YXZ'; scene.add(camera);
// image-based lighting: a soft studio (cool sky, warm key, magenta kicker) baked to a PMREM environment
{
  const env = new THREE.Scene(), box = (c, i, p, s) => { const m = new THREE.Mesh(new THREE.BoxGeometry(1, 1, 1), new THREE.MeshBasicMaterial({ color: new THREE.Color(c).multiplyScalar(i) })); m.position.set(...p); m.scale.set(...s); env.add(m); };
  env.add(new THREE.Mesh(new THREE.SphereGeometry(50, 32, 16), new THREE.ShaderMaterial({ side: THREE.BackSide, vertexShader: 'varying vec3 v; void main(){ v = normalize(position); gl_Position = projectionMatrix*modelViewMatrix*vec4(position,1.0); }', fragmentShader: 'varying vec3 v; void main(){ float h = v.y*0.5+0.5; vec3 c = mix(vec3(0.05,0.04,0.10), vec3(0.30,0.42,0.62), smoothstep(0.0,1.0,h)); gl_FragColor = vec4(c*1.3,1.0); }' })));
  box(0xfff0dc, 9, [18, 26, 14], [16, 1, 16]); box(0x9ad0ff, 5, [-28, 6, -10], [1, 22, 22]); box(0xff8ad8, 3, [10, -8, -28], [18, 10, 1]); box(0x7dffd0, 2, [0, -30, 8], [20, 1, 20]);
  const pm = new THREE.PMREMGenerator(renderer); scene.environment = pm.fromScene(env, 0.03).texture; pm.dispose();
}
scene.add(new THREE.HemisphereLight(0xbfd6ff, 0x1a1026, 0.38));
const sun = new THREE.DirectionalLight(0xffe9cf, 2.1); sun.position.set(.5, 1, .7); scene.add(sun);
const lamp = new THREE.PointLight(0xffffff, 0.9, 0, 0); camera.add(lamp);
// post-processing: ambient occlusion (N8AO) -> bloom -> tone map -> FXAA + grade
let composer=null,aoPass=null,dof=null,bloom=null,grade=null;
let fxOn=url.get('fx')==='1';
if (fxOn) try {
composer = new EffectComposer(renderer);
aoPass = new N8AOPass(scene, camera, 2, 2); composer.addPass(aoPass);
Object.assign(aoPass.configuration, { screenSpaceRadius: true, aoRadius: 26, distanceFalloff: 0.25, intensity: 3.2, halfRes: true, depthAwareUpsampling: true, gammaCorrection: false, logarithmicDepthBuffer: true, color: new THREE.Color(0x05030c) });
aoPass.setQualityMode('Medium');
// depth of field: a macro-lens look. Focus follows whatever sits in the middle of the view (sampled in the
// vertex shader), blur grows with relative defocus so it behaves the same at nm and µm scales.
dof = new ShaderPass({
  uniforms: { tDiffuse: { value: null }, tDepth: { value: null }, uFar: { value: 900 }, uPx: { value: new THREE.Vector2(1, 1) }, uMax: { value: 9 }, uFocus: { value: 0 } },
  vertexShader: `uniform sampler2D tDepth; uniform float uFar, uFocus; varying vec2 vUv; varying float vF;
    void main() { vUv = uv; float a = 0.0, n = 0.0;
      for (int i = -2; i <= 2; i++) for (int j = -2; j <= 2; j++) { float d = texture2D(tDepth, vec2(0.5) + vec2(float(i), float(j)) * 0.035).r; float w = d < 0.9995 ? 1.0 : 0.05; a += d * w; n += w; }
      vF = uFocus > 0.0 ? uFocus : pow(uFar + 1.0, a / n) - 1.0; gl_Position = vec4(position.xy, 0.0, 1.0); }`,
  fragmentShader: `uniform sampler2D tDiffuse, tDepth; uniform float uFar, uMax; uniform vec2 uPx; varying vec2 vUv; varying float vF;
    float coc(float d) { float z = pow(uFar + 1.0, d) - 1.0, r = vF / max(z, 1e-5); float c = r > 1.0 ? (r - 1.0) * 0.45 : (1.0 - r) * 0.95; return clamp(c - 0.28, 0.0, 1.0); }
    void main() { float d0 = texture2D(tDepth, vUv).r, c0 = coc(d0); vec4 acc = vec4(texture2D(tDiffuse, vUv).rgb, 1.0);
      float R = max(c0, 0.35) * uMax;
      for (int i = 1; i <= 22; i++) { float fi = float(i), r = sqrt(fi / 22.0) * R, a = fi * 2.39996; vec2 o = vec2(cos(a), sin(a)) * r * uPx;
        float d = texture2D(tDepth, vUv + o).r, c = coc(d); float w = step(r, max(c, d >= d0 ? c0 : 0.0) * uMax + 0.5); vec3 s = texture2D(tDiffuse, vUv + o).rgb; w *= 1.0 + dot(s, vec3(0.3)) * 0.6; acc += vec4(s, 1.0) * w; }
      gl_FragColor = vec4(acc.rgb / acc.a, 1.0); }`,
});
dof.uniforms.tDepth.value = aoPass.beautyRenderTarget.depthTexture; composer.addPass(dof);
dof.enabled = url.get('dof') === '1'; // off by default: it costs sharpness on the molecules
bloom = new UnrealBloomPass(new THREE.Vector2(2, 2), 0.26, 0.7, 0.95); composer.addPass(bloom);
composer.addPass(new OutputPass());
grade = new ShaderPass({
  uniforms: { tDiffuse: { value: null }, resolution: { value: new THREE.Vector2(1, 1) }, uTime: { value: 0 } },
  vertexShader: FXAAShader.vertexShader,
  fragmentShader: FXAAShader.fragmentShader.replace('void main()', 'uniform float uTime;\nvoid main()').replace(/\}\s*$/, `
    vec2 q = vUv - 0.5; float vg = smoothstep(0.95, 0.25, length(q * vec2(1.0, 0.82)));
    vec3 c = gl_FragColor.rgb; float l = dot(c, vec3(0.299, 0.587, 0.114));
    c = mix(vec3(l), c, 1.04);
    c = mix(c, c * c * (3.0 - 2.0 * c), 0.35);                                   // gentle S-curve
    c += (vec3(0.02, 0.0, -0.025) * smoothstep(0.35, 1.0, l) + vec3(-0.012, 0.0, 0.02) * (1.0 - smoothstep(0.0, 0.4, l))); // warm highlights, cool shadows
    c = c * (0.5 + 0.5 * vg);
    c += (fract(sin(dot(vUv * resolution.xy * 0.01 + uTime, vec2(12.9898, 78.233))) * 43758.5453) - 0.5) * 0.012;
    gl_FragColor = vec4(c, 1.0); }`),
});
composer.addPass(grade);
if (url.get('ao') === '0') aoPass.configuration.intensity = 0; if (url.get('bloom') === '0') bloom.enabled = false; if (url.get('aodbg')) aoPass.setDisplayMode(url.get('aodbg'));
} catch(e) { console.warn('Failed to initialize optional visual effects',e); fxOn=false;composer=null;aoPass=null;dof=null;bloom=null;grade=null; }
canvas.addEventListener('webglcontextlost',e=>{e.preventDefault(); stopped=true; window.NEPortable?.('3D graphics context was lost. Switched to the portable solver.');});
function resize() {
  const w = innerWidth, h = innerHeight; renderer.setSize(w, h, false); W.uRes.value.set(w*PR,h*PR);
 if(fxOn&&composer){composer.setPixelRatio(PR); composer.setSize(w,h);grade.uniforms.resolution.value.set(1/(w*PR),1/(h*PR));dof.uniforms.uPx.value.set(1/w,1/h);dof.uniforms.uMax.value=Math.max(5,h/95);dof.uniforms.tDepth.value=aoPass.beautyRenderTarget.depthTexture;}camera.aspect=w/h;camera.updateProjectionMatrix();
}
addEventListener('resize', resize); resize();

let stopped=false, paused=matchMedia('(prefers-reduced-motion: reduce)').matches;
let rh = RHEO.ecs, crowdT = 0, dragOn = localStorage.getItem('neDrag') !== '0', rheoKey = '';
// ---------------------------------------------------------------- build the cell
function build() {
  setGeos(PGEO);
  const rng = RNG(20240611);
  buildMorphology(rng); buildOrganelles(rng); buildNeurites(rng); buildExtras(RNG(4242)); buildMore(RNG(777)); finishMitos(); finishInstances(); buildTraffic(rng);
}

function dotTex() { const c = document.createElement('canvas'); c.width = c.height = 32; const x = c.getContext('2d'), g = x.createRadialGradient(16, 16, 0, 16, 16, 16); g.addColorStop(0, '#fff'); g.addColorStop(.6, '#fff'); g.addColorStop(1, 'rgba(255,255,255,0)'); x.fillStyle = g; x.fillRect(0, 0, 32, 32); return new THREE.CanvasTexture(c); }
// ---------------------------------------------------------------- crowd: molecules that fill the space around you
const CYTO = Object.keys(INFO).filter(k => (INFO[k].c === CAT.CY || INFO[k].c === CAT.SG || ['th', 'aadc', 'aldh1a1'].includes(k)) && INFO[k].g);
const NUCL = ['nucleosome', 'pol2', 'spliceosome', 'importin', 'hnrnp', 'tf', 'cohesin', 'topo2', 'preribosome', 'mrnp'];
const WEIGHT = { tmsb4: 3, crmp2: 2, stathmin: 1.2, prdx: .8, mdh: 1, pgam: 1, eef2: .8, arf1: 1, pebp1: 1, calbindin: 3, pvalb: 3, darpp32: 2.5, chat: 1.5, th: 2.4, aadc: 1.6, aldh1a1: 1.4, pka: .8, calcineurin: 1, gprotein: .8, sod1: 1.2, dj1: 1, lrrk2: .3, p97: .5, gs: .2, gad: .2, ache: .2, apoe: .3, bdnf: .2, catalase: .3, pink1: .3, parkin: .4, gba: .3, cathepsin_d: .3, tdp43: .4, synuclein: W.DA ? 2.2 : 1, actin_g: 3, tubulin: 3, gapdh: 2, calmodulin: 2, ubiquitin: 2, ribosome: 1.6, enolase: 1.5, hsc70: 1.5, hsp90: 1.5, cofilin: 1.5, profilin: 1.5, trna: 2, nucleosome: 7, hnrnp: 2.5, tf: 2, proteasome: .7, tric: .7, ferritin: .5, clathrin: .6, spliceosome: .7, preribosome: .7, mrnp: .8 };
const BOX = 1.3, crowd = { 1: [], 2: [] }; let crowdOn = true, focus = null, metab;
function buildCrowd() {
  const rng = RNG(99), mk = (ids, lvl, total) => {
    const wsum = ids.reduce((a, k) => a + (WEIGHT[k] || 1), 0);
    for (const id of ids) {
      const n = Math.max(6, Math.round(total * (WEIGHT[id] || 1) / wsum)), geo = PGEO[INFO[id].g], mesh = new THREE.InstancedMesh(geo, matFor(id), n), lo = geo.userData.lo ? new THREE.InstancedMesh(geo.userData.lo, matFor(id), n) : null;
      for (const m of [mesh, lo]) if (m) { m.frustumCulled = false; m.boundingSphere = new THREE.Sphere(V3(), 1e4); m.userData.id = id; m.visible = false; scene.add(m); }
      const off = new Float32Array(n * 3), q = [], ph = new Float32Array(n * 3);
      for (let i = 0; i < n; i++) { off[i * 3] = rng() * BOX; off[i * 3 + 1] = rng() * BOX; off[i * 3 + 2] = rng() * BOX; q.push(rng.quat()); ph[i * 3] = rng() * TAU; ph[i * 3 + 1] = rng() * TAU; ph[i * 3 + 2] = .3 + rng(); }
      crowd[lvl].push({ id, mesh, lo, n, off, q, ph, rNm: Math.max(1.2, geo.boundingSphere.radius / NM * .7), sz: clamp(Math.pow(2.4 / (geo.boundingSphere.radius / NM * .7), .8), .2, 2.2) }); W.stats.molecules += n;
    }
  };
  mk(CYTO, 1, 2600 * W.Q); mk(NUCL, 2, 2200 * W.Q);
  W.stats.kinds += CYTO.length + NUCL.length;
  buildMRNA(scene, Math.round(110 * Math.min(1.3, W.Q + .3)), BOX, PGEO[INFO.polysome.g], matFor('polysome'), W.pick);
  // ions & metabolites
  const n = 1400, pos = new Float32Array(n * 3), col = new Float32Array(n * 3), pal = [[.75, .55, 1], [1, .9, .4], [.45, 1, .55], [.6, .85, 1]];
  for (let i = 0; i < n; i++) { const c = pal[i % 4]; col.set(c, i * 3); }
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setAttribute('color', new THREE.BufferAttribute(col, 3));
  metab = new THREE.Points(g, new THREE.PointsMaterial({ size: .0045, map: dotTex(), alphaTest: .3, vertexColors: true, transparent: true, opacity: .85, depthWrite: false })); metab.frustumCulled = false;
  metab.userData.off = Float32Array.from({ length: n * 3 }, () => rng() * BOX); metab.userData.ph = Float32Array.from({ length: n * 3 }, () => rng() * TAU);
  add(metab, 'metabolites', false);
}
const _p = V3(), _m4 = new THREE.Matrix4(), _s = V3(), _zero = new THREE.Matrix4().makeScale(0, 0, 0);
const wrap = (o, c) => { let d = (o - c + BOX / 2) % BOX; if (d < 0) d += BOX; return c + d - BOX / 2; };
function keeper(loc) {
  const nuc = W.nuc, nl = W.nucleolus, ex = loc.ex;
  const notMito = (p) => !ex || segDist(p, ex.a, ex.b) > ex.r + .03;
  if (loc.crowd === 2) return (p) => p.distanceTo(nuc.c) < nuc.r - .12 && p.distanceTo(nl.c) > nl.r + .2;
  if (loc.key === 'soma') return (p) => ellipsoid(p) < .955 && p.distanceTo(nuc.c) > nuc.r + .12 && notMito(p);
  const { sph, cap } = loc;
  return (p) => ((sph && p.distanceToSquared(sph.c) < sph.r * sph.r) || (cap && segDist(p, cap.a, cap.b) < cap.r)) && notMito(p);
}
function updateCrowd(loc, dt, R) {
  const lvl = crowdOn ? loc.crowd : 0, c = camera.position, keep = lvl ? keeper(loc) : null;
  for (const L of [1, 2]) for (const k of crowd[L]) {
    const on = L === lvl || (focus && focus.id === k.id); k.mesh.visible = on; if (k.lo) k.lo.visible = on; if (!on) continue;
    const { off, q, n, mesh, lo } = k, st = steps(k.rNm, R, dt), sx = st.x, th = st.th; let nh = 0, nl = 0;
    if (focus && focus.id === k.id) mesh.setMatrixAt(nh++, _m4.compose(focus.pos, q[0], _s.set(1, 1, 1)));
    for (let i = 0; i < n && nh < n; i++) {
      const j = i * 3;
      // overdamped Brownian step: no velocity, no memory
      off[j] = (off[j] + gauss() * sx + BOX) % BOX; off[j + 1] = (off[j + 1] + gauss() * sx + BOX) % BOX; off[j + 2] = (off[j + 2] + gauss() * sx + BOX) % BOX; tumble(q[i], th);
      _p.set(wrap(off[j], c.x), wrap(off[j + 1], c.y), wrap(off[j + 2], c.z));
      const d = _p.distanceTo(c), sc = L !== lvl ? 0 : clamp((BOX / 2 - d) / .12, 0, 1) * clamp((d - .16) / .14, 0, 1);
      if (sc <= 0 || !keep(_p)) continue;
      _m4.compose(_p, q[i], _s.set(sc, sc, sc));
      if (lo && d > .3) lo.setMatrixAt(nl++, _m4); else mesh.setMatrixAt(nh++, _m4);
    }
    mesh.count = nh; mesh.instanceMatrix.needsUpdate = true; if (lo) { lo.count = nl; lo.instanceMatrix.needsUpdate = true; }
  }
  updateMRNA(dt, R, lvl, c, BOX, keep || (() => false));
  metab.visible = lvl > 0 || loc.key === 'cleft' || loc.key === 'mito';
  if (metab.visible) {
    const a = metab.geometry.attributes.position, o = metab.userData.off, sx = steps(.35, R, dt).x;
    for (let i = 0; i < a.count; i++) { const j = i * 3; o[j] = (o[j] + gauss() * sx + BOX) % BOX; o[j + 1] = (o[j + 1] + gauss() * sx + BOX) % BOX; o[j + 2] = (o[j + 2] + gauss() * sx + BOX) % BOX; a.setXYZ(i, wrap(o[j], c.x), wrap(o[j + 1], c.y), wrap(o[j + 2], c.z)); }
    a.needsUpdate = true;
  }
}

// ---------------------------------------------------------------- transmitter release at the nearest synapse
let sparks = null;
function buildSparks() {
  const mk = (n, color, size, id) => { const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(n * 3), 3)); const p = new THREE.Points(g, new THREE.PointsMaterial({ size, color, map: dotTex(), transparent: true, depthWrite: false, blending: THREE.AdditiveBlending })); p.frustumCulled = false; p.userData.seed = Float32Array.from({ length: n * 4 }, Math.random); add(p, id, false); return p; };
  sparks = { glu: mk(260, 0x7dff8a, .014, 'glutamate'), ca: mk(160, 0x5fe9ff, .016, 'calcium'), t: 0, b: null };
}
function updateSparks(dt) {
  const c = camera.position; let best = null, bd = 9;
  for (const b of W.boutons) { const d = b.az.distanceTo(c); if (d < bd) { bd = d; best = b; } }
  sparks.glu.visible = sparks.ca.visible = !!best && best.kind === 'glu'; if (!best || best.kind !== 'glu') return;
  sparks.elapsed=(sparks.elapsed||0)+dt; sparks.t = (sparks.t + dt / 2.6) % 1; const t = sparks.t, b = best, ax = b.axis;
  const ex = (Math.abs(ax.y) < .9 ? V3(0, 1, 0) : V3(1, 0, 0)).cross(ax).normalize(), ez = ax.clone().cross(ex), sp = W.spines.find(s => s.bt === b), Rs = .6 * b.r;
  const set = (P, f) => { const a = P.geometry.attributes.position, sd = P.userData.seed; for (let i = 0; i < a.count; i++) { const o = f(sd[i * 4], sd[i * 4 + 1], sd[i * 4 + 2], sd[i * 4 + 3]); a.setXYZ(i, b.az.x + ex.x * o[0] + ez.x * o[2] + ax.x * o[1], b.az.y + ex.y * o[0] + ez.y * o[2] + ax.y * o[1], b.az.z + ex.z * o[0] + ez.z * o[2] + ax.z * o[1]); } a.needsUpdate = true; };
  const site = Math.floor(sparks.elapsed / 2.6) * 2.4, sx = Math.cos(site) * Rs * .45, sz = Math.sin(site) * Rs * .45;
  set(sparks.glu, (u, v, w, k) => { const tt = clamp(t * 1.6 - k * .25, 0, 1), r = Math.sqrt(tt) * Rs * 1.3 * (.2 + u), a = v * TAU; return [sx * (1 - tt * .5) + r * Math.cos(a), -.005 - .06 * (w * Math.min(1, tt * 6)), sz * (1 - tt * .5) + r * Math.sin(a)]; });
  sparks.glu.material.opacity = t < .75 ? 1 : (1 - t) * 4;
  if (sp && b.kind === 'glu') { set(sparks.ca, (u, v, w, k) => { const tt = clamp(t * 1.5 - .15 - k * .3, 0, 1), r = Rs * .8 * Math.sqrt(u) * (1 + tt), a = v * TAU; return [r * Math.cos(a), -.08 - tt * sp.headR * 1.3 * (.3 + w), r * Math.sin(a)]; }); sparks.ca.material.opacity = t < .2 ? 0 : t < .8 ? 1 : (1 - t) * 5; } else sparks.ca.visible = false;
}

// ---------------------------------------------------------------- navigation
const keys = new Set(); let yaw = 0, pitch = 0, mode = 'fly', tween = null, dragging = false, moved = 0;
const st = { fly: .5, ride: .56 };
const flySpeed = () => .05 * Math.pow(600, st.fly), rideSpeed = () => .01 * Math.pow(1000, st.ride);
function syncSpeed() {
  const x = mode === 'ride' ? st.ride : st.fly; $('speed').value = x;
  $('speedv').textContent = mode === 'ride' ? `${(rideSpeed() / 3).toFixed(2)} µm/s (model speed)` : `${(flySpeed() / 3).toFixed(2)} µm/s`;
}
$('speed').oninput = (e) => { st[mode === 'ride' ? 'ride' : 'fly'] = +e.target.value; syncSpeed(); };
function setLook(q) { const e = new THREE.Euler().setFromQuaternion(q, 'YXZ'); yaw = e.y; pitch = e.x; }
function flyTo(pos, look, dur = 2.2, then) {
  if (mode === 'ride') endRide();
  const m = new THREE.Matrix4().lookAt(pos, look, V3(0, 1, 0)), q1 = new THREE.Quaternion().setFromRotationMatrix(m);
  const d = camera.position.distanceTo(pos); dur = clamp(dur * (.5 + d / 40), .8, 4.5);
  tween = { p0: camera.position.clone(), q0: camera.quaternion.clone(), p1: pos.clone(), q1, t: 0, dur, then };
}
addEventListener('keydown', (e) => { if (stopped || document.body.classList.contains('portable-mode') || /^(INPUT|BUTTON|TEXTAREA|SELECT)$/.test(e.target.tagName)) return; keys.add(e.code); if (e.code === 'Space') e.preventDefault(); if (e.code === 'Escape') { if (mode === 'ride') endRide(); endTour(); } });
addEventListener('keyup', (e) => keys.delete(e.code));
addEventListener('blur', () => keys.clear());
canvas.addEventListener('pointerdown', (e) => { dragging = true; moved = 0; canvas.setPointerCapture(e.pointerId); canvas.classList.add('drag'); });
canvas.addEventListener('pointermove', (e) => {
  if (!dragging) { hoverAt = [e.clientX, e.clientY]; return; }
  moved += Math.abs(e.movementX) + Math.abs(e.movementY);
  if (mode === 'ride') { ride.yaw -= e.movementX * .005; ride.pitch = clamp(ride.pitch + e.movementY * .005, -1.2, 1.4); }
  else { yaw -= e.movementX * .0032; pitch = clamp(pitch - e.movementY * .0032, -1.55, 1.55); tween = null; }
});
canvas.addEventListener('pointercancel',()=>{dragging=false;canvas.classList.remove('drag');});
canvas.addEventListener('pointerup', (e) => { dragging = false; canvas.classList.remove('drag'); if (moved < 5) clickAt(e.clientX, e.clientY); });
canvas.addEventListener('wheel', (e) => {
  e.preventDefault();
  if (mode === 'ride') ride.dist = clamp(ride.dist * Math.exp(e.deltaY * .001), .12, 4);
  else { st.fly = clamp(st.fly - e.deltaY * .0004, 0, 1); syncSpeed(); }
}, { passive: false });
const _f = V3(), _r = V3(), _v = V3();
function flyStep(dt) {
  camera.rotation.set(pitch, yaw, 0);
  const k = (c) => keys.has(c) ? 1 : 0, fz = k('KeyW') + k('ArrowUp') - k('KeyS') - k('ArrowDown'), fx = k('KeyD') + k('ArrowRight') - k('KeyA') - k('ArrowLeft'), fy = k('Space') + k('KeyE') - k('KeyC') - k('KeyQ');
  if (!fz && !fx && !fy) return;
  if (focus) focus = null; endTour(true);
  camera.getWorldDirection(_f); _r.crossVectors(_f, camera.up).normalize();
  _v.set(0, 0, 0).addScaledVector(_f, fz).addScaledVector(_r, fx).addScaledVector(camera.up, fy).normalize();
  camera.position.addScaledVector(_v, flySpeed() * (dragOn ? rh.bot : 1) * (keys.has('ShiftLeft') || keys.has('ShiftRight') ? 4 : 1) * dt);
}

// ---------------------------------------------------------------- the microbot (you)
const bot = new THREE.Group();
function buildBot() {
  const hull = new THREE.Mesh(new THREE.CapsuleGeometry(.5, 1.4, 6, 14).rotateX(Math.PI / 2), new THREE.MeshStandardMaterial({ color: 0xcfd8e8, metalness: .7, roughness: .3 }));
  const band = new THREE.Mesh(new THREE.TorusGeometry(.52, .07, 6, 20), new THREE.MeshStandardMaterial({ color: 0x2f6df0, emissive: 0x2f6df0, emissiveIntensity: 1.5 })); band.position.z = -.3;
  const eye = new THREE.Mesh(new THREE.SphereGeometry(.2, 12, 8), new THREE.MeshBasicMaterial({ color: 0xaef4ff })); eye.position.z = -1.15;
  const tail = new THREE.Group(); tail.position.z = 1.2;
  for (let k = 0; k < 2; k++) { const pts = []; for (let i = 0; i <= 24; i++) { const a = i * .55 + k * Math.PI; pts.push(V3(Math.cos(a) * .22 * Math.min(1, i / 5), Math.sin(a) * .22 * Math.min(1, i / 5), i * .09)); } tail.add(new THREE.Mesh(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), 40, .035, 5), new THREE.MeshStandardMaterial({ color: 0x8fb4ff, metalness: .4, roughness: .4 }))); }
  bot.add(hull, band, eye, tail); bot.userData.tail = tail; bot.scale.setScalar(.0045); bot.position.set(0, -.04, -.1); camera.add(bot);
}

// ---------------------------------------------------------------- riding a motor
const ride = { kind: null, s: 0, dir: 1, yaw: .55, pitch: .28, dist: .3, s0: 0, g: null };
let rideP = null;
function buildRider() {
  rideP = W.rideTracks[0].P;
  // normal that points toward the middle of the axon, so the cargo stays inside
  const ax = W.neurites.filter(n => n.kind === 'axon' || n.kind === 'terminal').flatMap(n => n.S), S = rideP.S;
  for (const a of S) { let b = null, bd = 1e9; for (const q of ax) { const d = q.p.distanceToSquared(a.p); if (d < bd) { bd = d; b = q; } } const v = b.p.clone().sub(a.p); v.addScaledVector(a.t, -v.dot(a.t)); a.inw = v.length() > .02 ? v.normalize() : a.n.clone(); }
  for (let k = 0; k < 4; k++) for (let i = 1; i < S.length - 1; i++) S[i].inw.add(S[i - 1].inw).add(S[i + 1].inw).normalize();
  const mk = (kind, body, part, xs) => {
    const g = new THREE.Group(), mat = matFor(kind); g.add(new THREE.Mesh(PGEO[body], mat));
    g.userData.feet = xs.map(x => { const m = new THREE.Mesh(PGEO[part], mat); m.userData.x = x * NM; g.add(m); return m; });
    const cargo = new THREE.Mesh(new THREE.IcosahedronGeometry(.17, 3), soft(kind === 'kinesin' ? 0xe9e2c8 : 0x80ed99, .55)); cargo.position.set(0, (kind === 'kinesin' ? .215 : .17) + .16, -.036); g.add(cargo);
    const rng = RNG(5); for (let i = 0; i < 26; i++) { const d = rng.dir(), m = new THREE.Mesh(PGEO[i % 3 ? 'glut3' : 'vatpase'], matFor(i % 3 ? 'trkb' : 'vatpase')); m.position.copy(cargo.position).addScaledVector(d, .17); m.quaternion.setFromUnitVectors(V3(0, 1, 0), d); g.add(m); }
    g.visible = false; scene.add(g); return g;
  };
  ride.rigs = { kinesin: mk('kinesin', 'kin_body', 'kin_head', [0, 0]), dynein: mk('dynein', 'dyn_body', 'dyn_leg', [-6, 6]) };
}
function startRide(kind) {
  endTour(); tween = null; focus = null; if (ride.g) ride.g.visible = false;
  mode = 'ride'; ride.kind = kind; ride.dir = kind === 'kinesin' ? 1 : -1; ride.s = ride.s0 = kind === 'kinesin' ? 1.2 : rideP.len - 1.2; ride.g = ride.rigs[kind]; ride.g.visible = true; bot.visible = false;
  $('bFly').classList.remove('on'); $('bKin').classList.toggle('on', kind === 'kinesin'); $('bDyn').classList.toggle('on', kind === 'dynein'); syncSpeed(); showInfo(kind, false);
}
function endRide(msg) {
  if (mode !== 'ride') return; mode = 'fly'; ride.g.visible = false; bot.visible = true; setLook(camera.quaternion);
  $('bFly').classList.add('on'); $('bKin').classList.remove('on'); $('bDyn').classList.remove('on'); syncSpeed(); note = msg ? [msg, performance.now() + 7000] : null;
}
const _x = V3(), _z = V3(), _n = V3(), _o = V3(), _bm = new THREE.Matrix4();
function rideStep(dt) {
  ride.s += ride.dir * rideSpeed() * dt;
  if (ride.dir > 0 && ride.s > rideP.len - .5) return endRide('You have arrived at the presynaptic terminal — cargo delivered.');
  if (ride.dir < 0 && ride.s < .8) return endRide('Back in the cell body — cargo delivered to the soma.');
  const x = clamp(ride.s / rideP.len, 0, 1) * rideP.n, i = Math.min(rideP.n - 1, Math.floor(x)), a = rideP.at(ride.s);
  _n.copy(rideP.S[i].inw).lerp(rideP.S[i + 1].inw, x - i); _z.copy(a.t).multiplyScalar(ride.dir); _n.addScaledVector(_z, -_n.dot(_z)).normalize(); _x.crossVectors(_n, _z);
  const g = ride.g; g.position.copy(a.p).addScaledVector(_n, MT_R); g.quaternion.setFromRotationMatrix(_bm.makeBasis(_x, _n, _z));
  // hand-over-hand stepping: 8 nm per step, each foot swings 16 nm
  const u = Math.abs(ride.s - ride.s0) / (8 * NM), k = Math.floor(u), f = u - k, sw = smooth(f), feet = g.userData.feet;
  const stance = feet[k % 2], swing = feet[(k + 1) % 2];
  if (ride.kind === 'kinesin') { stance.position.set(stance.userData.x, 0, (-8 * f + 4) * NM); swing.position.set(swing.userData.x + Math.sin(Math.PI * f) * 2.5 * NM * (k % 2 ? 1 : -1), Math.sin(Math.PI * f) * 3 * NM, (-8 + 16 * sw - 8 * f + 4) * NM); stance.rotation.set(0, 0, 0); swing.rotation.set(0, Math.sin(Math.PI * f) * 1.2 * (k % 2 ? 1 : -1), 0); } else { for(const foot of feet) foot.position.set(foot.userData.x,0,0); }
  _o.copy(_z).multiplyScalar(-1).applyAxisAngle(_n, ride.yaw).applyAxisAngle(_v.crossVectors(_n, _o).normalize(), -ride.pitch);
  const tgt = _f.copy(g.position).addScaledVector(_n, .11);
  camera.position.copy(tgt).addScaledVector(_o, ride.dist); camera.up.copy(_n); camera.lookAt(tgt); camera.up.set(0, 1, 0);
  ride.steps = Math.floor(u);
}

// ---------------------------------------------------------------- encyclopedia, picking, labels
let selected = null, note = null, hoverAt = null;
const isCrowd = (id) => CYTO.includes(id) || NUCL.includes(id);
function goTo(id) {
  if (isCrowd(id)) {
    const nuc = NUCL.includes(id), pos = nuc ? W.nuc.c.clone().add(V3(-2.4, -1.4, 2.2)) : V3(6.2, -5.2, 5.6), look = nuc ? W.nucleolus.c : W.nuc.c;
    const R = PGEO[INFO[id].g].boundingSphere.radius, dir = look.clone().sub(pos).normalize();
    focus = { id, pos: pos.clone().addScaledVector(dir, Math.max(.05, R * 4.5)) }; flyTo(pos, look); return;
  }
  focus = null; const s = W.sites[id]; if (s) flyTo(s.pos, s.look);
}
function showInfo(id, fly) {
  const i = INFO[id]; if (!i) return; selected = id;
  $('card').hidden = false; $('cardCat').textContent = i.c; $('cardName').textContent = i.n; $('cardDesc').textContent = i.d || '';
  $('cardFacts').innerHTML = ''; for (const f of i.f || []) { const li = document.createElement('li'); li.textContent = f; $('cardFacts').append(li); }
  $('cardTx').innerHTML = cardExtra(id) + protCard(id) + (i.g && PGEO[i.g] && !['sph', 'blob', 'ring', 'rbc'].includes(i.g) ? rheoCard(PGEO[i.g].boundingSphere.radius / NM * .7, i.c, rh) : '') + (STRUCT[i.g] ? `<div class="tx"><small>Shape: molecular surface computed from PDB ${STRUCT[i.g].pdb} (${STRUCT[i.g].atoms.toLocaleString()} atoms)</small><br><button class="molBtn" data-pdb="${STRUCT[i.g].pdb.split(',')[0]}" data-name="${i.n.replace(/"/g, '')}">Open real structure in Mol*</button></div>` : ''); $('atlas').hidden = true;
  $('cardGo').hidden = !(W.sites[id] || isCrowd(id)); if (fly) goTo(id);
  const m = matFor(id); if (m.emissive && !i.em) { m.emissive.set(0xffffff); m.emissiveIntensity = .5; setTimeout(() => { m.emissiveIntensity = 0; m.emissive.set(0); }, 900); }
}
$('cardGo').onclick = () => selected && goTo(selected); $('cardClose').onclick = () => { $('card').hidden = true; };
function buildList() {
  const list = $('list'), byCat = {};
  for (const id in INFO) (byCat[INFO[id].c] ||= []).push(id);
  let total = 0;
  for (const key in CAT) {
    const cat = CAT[key], ids = (byCat[cat] || []).sort((a, b) => INFO[a].n.localeCompare(INFO[b].n)); if (!ids.length) continue; total += ids.length;
    const d = document.createElement('details'); d.open = ['M', 'O'].includes(key);
    const s = document.createElement('summary'), cb = document.createElement('input'); cb.type = 'checkbox'; cb.checked = true; cb.title = 'Show / hide';
    cb.onclick = (e) => { e.stopPropagation(); if (W.groups[cat]) W.groups[cat].visible = cb.checked; if (key === 'CY') { crowdOn = cb.checked; $('tCrowd').checked = cb.checked; } };
    s.append(cb, cat, Object.assign(document.createElement('i'), { textContent: ids.length })); d.append(s);
    for (const id of ids) { const it = document.createElement('div'); it.className = 'it'; it.dataset.q = (INFO[id].n + ' ' + id).toLowerCase(); const dot = document.createElement('b'); if (INFO[id].col !== undefined) dot.style.background = '#' + new THREE.Color(INFO[id].col).getHexString(); it.append(dot, INFO[id].n); it.onclick = () => showInfo(id, true); d.append(it); }
    list.append(d);
  }
  $('search').placeholder = `Search ${total} structures: kinesin, PSD-95, Golgi…`;
  $('search').oninput = (e) => { const q = e.target.value.trim().toLowerCase(); for (const d of list.children) { let any = false; for (const it of d.querySelectorAll('.it')) { const ok = !q || it.dataset.q.includes(q); it.style.display = ok ? '' : 'none'; any ||= ok; } d.style.display = any ? '' : 'none'; if (q) d.open = true; } };
}
const ray = new THREE.Raycaster(), ndc = new THREE.Vector2(); ray.near = .01;
function pick(x, y) {
  ndc.set(x / innerWidth * 2 - 1, -(y / innerHeight) * 2 + 1); ray.setFromCamera(ndc, camera); ray.far = 120;
  const objs = W.pick.filter(o => o.visible && o.parent.visible); for (const L of [1, 2]) for (const k of crowd[L]) if (k.mesh.visible) objs.push(k.mesh);
  const hits = ray.intersectObjects(objs, false); if (!hits.length) return null;
  const solidHit = hits.find(h => h.object.material.depthWrite !== false);
  const h = solidHit && solidHit.distance < Math.max(30, hits[0].distance * 6) ? solidHit : hits[0];
  lastHit = h; return h.object.userData.id;
}
let lastHit = null;
function clickAt(x, y) { const id = pick(x, y); if (!id) return; showInfo(id, false); if (id === 'mrna' && lastHit.object.userData.chains) { const ch = chainOf(lastHit.instanceId); if (ch && ch.gene) $('cardDesc').textContent += ` This synthetic chain was assigned the label ${ch.gene}; its location is not measured.`; } }
const labelEls = [];
function buildLabels() { for (const l of W.labels) { const el = document.createElement('div'); el.className = 'lab'; el.textContent = l.text; el.onclick = () => showInfo(l.id, true); $('labels').append(el); labelEls.push(el); } }
function updateLabels() {
  const on = $('tLabels').checked;
  W.labels.forEach((l, i) => {
    const el = labelEls[i], d = l.pos.distanceTo(camera.position); _p.copy(l.pos).project(camera);
    const vis = on && d < l.range * 1.6 && d > l.range * .04 && _p.z < 1 && Math.abs(_p.x) < 1 && Math.abs(_p.y) < 1;
    el.style.display = vis ? '' : 'none'; if (vis) { el.style.left = (_p.x * .5 + .5) * innerWidth + 'px'; el.style.top = (-_p.y * .5 + .5) * innerHeight + 'px'; el.style.opacity = clamp(2.2 - d / l.range * 1.6, .25, 1); }
  });
}

// ---------------------------------------------------------------- guided tour
let tourI = -1; const ORDER = ['Soma overview', 'Inside the nucleus', 'Nuclear pore complexes', 'Rough ER — Nissl body', 'Golgi apparatus', 'Inside a mitochondrion', 'Lysosome', 'Centrosome & primary cilium', 'Inhibitory synapse on the soma', 'Inside a dendrite', 'Mushroom spine synapse', 'Inside the presynaptic bouton', 'Synaptic cleft', 'Inside the spine head — the PSD', 'Axon initial segment', 'Node of Ranvier', 'Myelin & oligodendrocyte', 'Axon terminals on the next neuron'];
function tourGo(i) { const T = W.tour; tourI = (i + T.length) % T.length; const s = T[tourI]; $('tourbox').hidden = false; $('tourName').textContent = `${tourI + 1}/${T.length} · ${s.name}`; $('tourBlurb').textContent = s.blurb; $('bTour').classList.add('on'); focus = null; flyTo(s.pos, s.look, 2.6); }
function endTour(keepBox) { if (tourI < 0) return; if (!keepBox) { tourI = -1; $('tourbox').hidden = true; $('bTour').classList.remove('on'); } }
$('bTour').onclick = () => tourI < 0 ? tourGo(0) : endTour(); $('tourNext').onclick = () => tourGo(tourI + 1); $('tourPrev').onclick = () => tourGo(tourI - 1); $('tourEnd').onclick = () => endTour();
$('bFly').onclick = () => endRide(); $('bKin').onclick = () => startRide('kinesin'); $('bDyn').onclick = () => startRide('dynein');
window.__cardRefresh = () => { if (selected && !$('card').hidden) $('cardTx').innerHTML = cardExtra(selected); };
$('cardTx').onclick = (e) => { const g = e.target.closest('.gb'); if (g) selectGene(g.dataset.g); };
$('bAtlas').onclick = () => { const a = $('atlas'); a.hidden = !a.hidden; if (!a.hidden) { $('card').hidden = true; $('prot').hidden = true; } };
$('bProt').onclick = () => { const a = $('prot'); a.hidden = !a.hidden; if (!a.hidden) { $('card').hidden = true; $('atlas').hidden = true; } };
$('tXray').checked = W.XRAY; $('tXray').onchange = (e) => { localStorage.setItem('neXray', e.target.checked ? '1' : '0'); url.delete('xray'); location.search = url.toString(); };
$('tFx').checked = fxOn; $('tFx').onchange = (e) => { url.set('fx',e.target.checked?'1':'0'); location.search=url.toString(); };
$('bRheo').onclick = () => { const r = $('rheo'); r.hidden = !r.hidden; rheoKey = ''; localStorage.setItem('neRheo', r.hidden ? '0' : '1'); $('bRheo').classList.toggle('on', !r.hidden); };
$('rheo').hidden = localStorage.getItem('neRheo') !== '1'; $('bRheo').classList.toggle('on', !$('rheo').hidden);
$('tDrag').checked = dragOn; $('tDrag').onchange = (e) => { dragOn = e.target.checked; localStorage.setItem('neDrag', dragOn ? '1' : '0'); };
$('bHelp').onclick = () => { $('help').hidden = false; }; $('helpClose').onclick = () => { $('help').hidden = true; };
$('tCrowd').onchange = (e) => { crowdOn = e.target.checked; };
$('cell').innerHTML = Object.entries(CELLS).map(([k, c]) => `<option value="${k}">${c.n}</option>`).join(''); $('cell').value = W.CELL; $('cell').title = W.CT.note || $('cell').title; $('cell').onchange = (e) => { localStorage.setItem('neCell', e.target.value); url.set('cell', e.target.value); url.delete('site'); url.delete('tour'); location.search = url.toString(); };
$('qual').onchange = (e) => { localStorage.setItem('neQ', e.target.value); url.set('q', e.target.value); location.search = url.toString(); };
$('bAP').onclick = () => { if(paused){paused=false; syncPause();} fire(); };
function syncPause(){$('bPause').textContent=paused?'Resume motion':'Pause motion';$('bPause').setAttribute('aria-pressed',String(paused));}
$('bPause').onclick=()=>{paused=!paused;syncPause();};syncPause();
$('bScope').onclick = () => { const r = $('spike'); r.hidden = !r.hidden; localStorage.setItem('neScope', r.hidden ? '0' : '1'); $('bScope').classList.toggle('on', !r.hidden); };
$('spike').hidden = url.get('scope') !== '1' && localStorage.getItem('neScope') !== '1'; $('bScope').classList.toggle('on', !$('spike').hidden);
$('tAuto').onchange = (e) => setAuto(e.target.checked);

const FOGC = { ecs: 0x060a1a, oligo: 0x060a1a, soma: 0x0a2030, nucleus: 0x171233, nucleolus: 0x201038, mito: 0x2a170d, spine: 0x0b2030, bouton: 0x1c1a10, cleft: 0x0d1a14 }, _fogC = new THREE.Color();
// ---------------------------------------------------------------- main loop
let last = performance.now(), fpsA = 60, frame = 0, loc = { key: 'ecs', name: '', crowd: 0 }, fogD = .006;
let motionT=0;
function tick(now) {
  if(stopped||document.body.classList.contains('portable-mode'))return;
  try {
  const wallDt=Math.max(0,(now-last)/1000),dt=Math.min(.05,wallDt); last=now; frame++; if(!paused)motionT+=dt;const t=motionT;
  if (tween) { tween.t += dt / tween.dur; const k = smooth(tween.t); camera.position.lerpVectors(tween.p0, tween.p1, k); camera.quaternion.slerpQuaternions(tween.q0, tween.q1, k); if (tween.t >= 1) { setLook(camera.quaternion); const th = tween.then; tween = null; th && th(); } }
  else if (mode === 'ride') rideStep(paused?0:dt); else flyStep(dt);
  camera.updateMatrixWorld();
  if (frame % 3 === 0 || mode === 'ride') loc = locate(camera.position);
  W.uOpen.value = mode === 'ride' ? 1 : 0; rh = rheoFor(loc);
  if(!paused){updateExtras(dt,t);updateTraffic(dt);if(dt>0)updateCrowd(loc,dt,rh);if(frame%120===5)setGenes(()=>randomGene(loc.key==='soma'));updateSparks(dt);updateSpike(dt,!$('spike').hidden);}
  bot.userData.tail.rotation.z = t * 14;
  const fd = loc.key === 'ecs' || loc.key === 'oligo' ? .0055 : loc.key === 'soma' || loc.key === 'nucleus' || loc.key === 'nucleolus' ? .03 : .045; fogD += (fd - fogD) * Math.min(1, dt * 2); scene.fog.density = fogD;
  _fogC.set(FOGC[loc.key] ?? (loc.crowd ? 0x0a1d2c : 0x060a1a)); BG.lerp(_fogC, Math.min(1, dt * 2.5)); scene.fog.color.copy(BG);
  updateLOD(camera.position);
  if(grade)grade.uniforms.uTime.value = t % 10;
  if (fxOn) { try { composer.render(dt); } catch(e) { console.warn('Optional effects disabled',e);fxOn=false;$('tFx').checked=false;renderer.setRenderTarget(null);renderer.render(scene,camera); } } else renderer.render(scene,camera);
  updateLabels();
  if (frame % 6 === 0) {
    if (rheoKey !== rh.name + dragOn && !$('rheo').hidden) { rheoKey = rh.name + dragOn; rheoPanel($('rheoBody'), rh, dragOn ? rh.bot : 1); }
    $('where').textContent = mode === 'ride' ? `Riding ${ride.kind === 'kinesin' ? 'kinesin-1 → plus end' : 'dynein → minus end'} · ${loc.name}` : loc.name;
    $('sub').textContent = note && now < note[1] ? note[0] : mode === 'ride' ? `${ride.kind==='kinesin'?(ride.steps || 0).toLocaleString()+' idealized steps · ':'Illustrative return transport · '} ${(Math.abs(ride.s - ride.s0) / 3).toFixed(2)} µm travelled — drag to orbit, scroll to zoom, Esc to hop off` : focus ? `Illustrative object: ${INFO[focus.id].n}` : '';
    fpsA += (1 / Math.max(wallDt, .001) - fpsA) * .2; $('fps').textContent = `${fpsA.toFixed(0)} fps · ${W.stats.molecules.toLocaleString()} scene instances · ${W.stats.kinds} kinds`;
    if (hoverAt && !dragging) { const id = pick(hoverAt[0], hoverAt[1]), tip = $('tip'); tip.hidden = !id; if (id) { tip.textContent = INFO[id].n; tip.style.left = hoverAt[0] + 14 + 'px'; tip.style.top = hoverAt[1] + 14 + 'px'; } hoverAt = null; }
  }
  requestAnimationFrame(tick);
  } catch(e) { stopped=true; console.error('3D update failed',e); window.NEPortable?.('3D update failed ('+e.message+'). Switched to the portable numerical model.'); }
}
async function start() {
  try { await Promise.race([loadStructures(),new Promise((_,reject)=>setTimeout(()=>reject(Error('protein structure loading timed out')),15000))]); }
  catch (e) { console.warn('Protein geometry unavailable',e); throw new Error('Protein geometry unavailable; no partial 3D scene is shown'); }
  initProteome((id, fly) => { $('prot').hidden = true; showInfo(id, fly); }).then(() => { if (url.get('prot')) $('prot').hidden = false; }).catch((e) => console.log('proteome failed', e.message));
  const atlasReady = (tex) => initAtlas(scene, tex, flyTo).then(() => { if (url.get('atlas')) { $('atlas').hidden = false; if (url.get('atlas') === 'mm') document.querySelector('#atTabs [data-t=mm]').click(); } if (url.get('ghost')) showGhost(); if (url.get('gene')) selectGene(url.get('gene')); }).catch((e) => {console.log('atlas failed ' + e.message);$('bAtlas').title='Measured data layers failed to load';return false;});
  const t0 = performance.now();
  build(); buildCrowd(); buildSparks(); buildSpike(scene, W.Q || 1); buildBot(); buildRider(); buildList(); buildLabels();
  $('bAtlas').disabled=true; $('bAtlas').title='Loading measured data layers…';
  atlasReady(dotTex()).then(ok=>{if(ok!==false){$('bAtlas').disabled=false;$('bAtlas').title='Open spatial transcriptome and morphology source layers';}});
  W.tour.sort((a, b) => (ORDER.indexOf(a.name) + 99) % 99 - (ORDER.indexOf(b.name) + 99) % 99);
  console.log('built', JSON.stringify(W.stats), JSON.stringify(renderer.info.memory), 'spines', W.spines.length, 'boutons', W.boutons.length, 'mitos', W.mitos.length, 'tour', W.tour.length, 'missing', Object.keys(INFO).filter(k => !W.sites[k] && !isCrowd(k) && !['mito_inner', 'metabolites'].includes(k)).join(','));
  camera.position.set(20, 12, 38); camera.lookAt(4, 3, 0); setLook(camera.quaternion); syncSpeed();
  $('loading').hidden = true;
  initMol(); if (url.get('mol')) { $('help').hidden = true; openMol(url.get('mol'), 'Test'); }
  if (url.get('view')) { $('help').hidden = true; const v = url.get('view').split(',').map(Number); camera.position.set(v[0], v[1], v[2]); camera.lookAt(v[3] || 0, v[4] || 0, v[5] || 0); setLook(camera.quaternion); }
  if (url.get('prot') || url.get('atlas')) $('help').hidden = true;
  if (url.get('site')) { $('help').hidden = true; const s = W.sites[url.get('site')]; if (isCrowd(url.get('site'))) { goTo(url.get('site')); tween.t = 1; } else if (s) { camera.position.copy(s.pos); camera.lookAt(s.look); setLook(camera.quaternion); } }
  else if (url.get('ghost')) { $('help').hidden = true; camera.position.set(230, 90, 280); camera.lookAt(0, 50, 0); setLook(camera.quaternion); }
  else if (url.get('tour')) { $('help').hidden = true; const s = W.tour[+url.get('tour')] || W.tour.find(t => t.name.includes(url.get('tour'))); if(s){camera.position.copy(s.pos); camera.lookAt(s.look); setLook(camera.quaternion);} }
  else if (['kinesin','dynein'].includes(url.get('ride'))) { $('help').hidden = true; startRide(url.get('ride')); if (url.get('s')) ride.s = +url.get('s'); }
  else if (!url.get('view') && !url.get('prot') && !url.get('atlas') && !localStorage.getItem('neSeen')) { $('help').hidden = false; localStorage.setItem('neSeen', '1'); }
  W.sites.mito_inner ||= W.sites.cristae; W.sites.metabolites ||= { pos: V3(6.2, -5.2, 5.6), look: W.nuc.c.clone() };
  window.NE = { W, camera, goTo, showInfo, startRide, ride, INFO, renderer, missing: () => Object.keys(INFO).filter(k => !W.sites[k] && !isCrowd(k)) };
  document.title = 'Neuron Explorer'; window.__ready = true;
  camera.updateMatrixWorld(); updateLOD(camera.position, 1e9); loc = locate(camera.position); BG.set(FOGC[loc.key] ?? (loc.crowd ? 0x0a1d2c : 0x060a1a)); frame = 5;
  requestAnimationFrame(tick);
}
setTimeout(() => { start().catch(e=>{stopped=true;console.error('3D startup failed',e);window.NEPortable?.('3D startup failed ('+e.message+'). Switched to the portable numerical model.');}); }, 60);
