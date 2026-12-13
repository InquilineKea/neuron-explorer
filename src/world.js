import * as THREE from 'three';
import { mergeGeometries } from 'three/addons/utils/BufferGeometryUtils.js';
import { INFO, DA, CELL, CELLS } from './data.js';

export const TAU = Math.PI * 2;
export const V3 = (x = 0, y = 0, z = 0) => new THREE.Vector3(x, y, z);
export const clamp = (x, a, b) => Math.min(b, Math.max(a, x));
export const smooth = (x) => { x = clamp(x, 0, 1); return x * x * (3 - 2 * x); };
const YAX = V3(0, 1, 0);

export function RNG(seed) {
  let a = seed >>> 0;
  const f = () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
  f.range = (lo, hi) => lo + (hi - lo) * f();
  f.pick = (arr) => arr[Math.floor(f() * arr.length)];
  f.dir = () => { const u = f() * 2 - 1, th = f() * TAU, s = Math.sqrt(1 - u * u); return V3(s * Math.cos(th), u, s * Math.sin(th)); };
  f.quat = () => new THREE.Quaternion().setFromAxisAngle(f.dir(), f() * TAU);
  return f;
}

export const W = {
  scene: null, groups: {}, pick: [], sites: {}, labels: [], tour: [],
  neurites: [], spines: [], boutons: [], mitos: [], tracks: [], rideTracks: [], golgi: [], erPatches: [],
  Q: 1, timeScale: 1, stats: { molecules: 0, kinds: 0 },
  soma: { c: V3(0, 0, 0), r: V3(11, 12.5, 11) },
  nuc: { c: V3(0, 1, 0), r: 4.8 },
  nucleolus: { c: V3(1.3, 1.8, -0.9), r: 1.35 },
  DA, CELL, CT: CELLS[CELL], axon: null, cilium: null, oligo: null, uAP: { value: -10 },
};

export function toCol(c) {
  if (c === undefined) return [1, 1, 1];
  if (c <= 2) return [c, c, c];
  const k = new THREE.Color(c); return [k.r, k.g, k.b];
}
// normalise a geometry: non-indexed, no uv, with normals and a colour attribute
export function prep(g, color) {
  if (g.index) g = g.toNonIndexed();
  if (g.attributes.uv) g.deleteAttribute('uv');
  if (!g.attributes.normal) g.computeVertexNormals();
  if (!g.attributes.color || color !== undefined) {
    const n = g.attributes.position.count, c = new Float32Array(n * 3), k = toCol(color);
    for (let i = 0; i < n; i++) { c[i * 3] = k[0]; c[i * 3 + 1] = k[1]; c[i * 3 + 2] = k[2]; }
    g.setAttribute('color', new THREE.BufferAttribute(c, 3));
  }
  return g;
}
export function merge(list) { return mergeGeometries(list.map(g => prep(g)), false); }
export function mergeRaw(list) { return mergeGeometries(list, false); }

export function qFromY(dir, spin = 0) {
  const q = new THREE.Quaternion().setFromUnitVectors(YAX, dir);
  if (spin) q.multiply(new THREE.Quaternion().setFromAxisAngle(YAX, spin));
  return q;
}
export function qBasis(x, y, z) { return new THREE.Quaternion().setFromRotationMatrix(new THREE.Matrix4().makeBasis(x, y, z)); }

export class Path {
  constructor(pts, step = 0.3) {
    this.curve = new THREE.CatmullRomCurve3(pts, false, 'centripetal');
    this.curve.arcLengthDivisions = Math.max(60, pts.length * 30);
    this.len = this.curve.getLength();
    const n = this.n = Math.max(2, Math.ceil(this.len / step));
    const fr = this.curve.computeFrenetFrames(n, false);
    this.S = [];
    for (let i = 0; i <= n; i++) this.S.push({ p: this.curve.getPointAt(i / n), t: fr.tangents[i], n: fr.normals[i], b: fr.binormals[i], s: i / n * this.len, r: 1 });
  }
  setRadius(fn) { for (const a of this.S) a.r = fn(a.s, this.len); return this; }
  at(s) {
    const x = clamp(s / this.len, 0, 1) * this.n, i = Math.min(this.n - 1, Math.floor(x)), f = x - i, A = this.S[i], B = this.S[i + 1];
    return { p: A.p.clone().lerp(B.p, f), t: A.t.clone().lerp(B.t, f).normalize(), n: A.n.clone().lerp(B.n, f).normalize(), b: A.b.clone().lerp(B.b, f).normalize(), r: A.r + (B.r - A.r) * f, s };
  }
  // point offset from the axis; dist<0 means "fraction of local radius" = -dist
  off(s, ang, dist) {
    const a = this.at(s), d = a.n.clone().multiplyScalar(Math.cos(ang)).addScaledVector(a.b, Math.sin(ang));
    const dd = dist < 0 ? -dist * a.r : dist;
    return { p: a.p.clone().addScaledVector(d, dd), nrm: d, t: a.t, r: a.r };
  }
  offsetPts(ang, frac, s0, s1, step = 1.5, twist = 0) {
    const pts = []; const n = Math.max(2, Math.ceil((s1 - s0) / step));
    for (let i = 0; i <= n; i++) { const s = s0 + (s1 - s0) * i / n; pts.push(this.off(s, ang + twist * s, -frac).p); }
    return pts;
  }
  tube(radial, s0 = 0, s1 = this.len, rfn = null, uScale = 1, step = null) {
    const ds = step || this.len / this.n, ss = [];
    for (let s = s0; s < s1 - 1e-6; s += ds) ss.push(s); ss.push(s1);
    const w = radial + 1, pos = new Float32Array(ss.length * w * 3), nor = new Float32Array(ss.length * w * 3), uv = new Float32Array(ss.length * w * 2), idx = [];
    let k = 0, ku = 0;
    for (const s of ss) {
      const a = this.at(s), r = rfn ? rfn(s, a.r) : a.r;
      for (let j = 0; j <= radial; j++) {
        const an = j / radial * TAU, c = Math.cos(an), sn = Math.sin(an);
        const nx = a.n.x * c + a.b.x * sn, ny = a.n.y * c + a.b.y * sn, nz = a.n.z * c + a.b.z * sn;
        pos[k] = a.p.x + nx * r; pos[k + 1] = a.p.y + ny * r; pos[k + 2] = a.p.z + nz * r;
        nor[k] = nx; nor[k + 1] = ny; nor[k + 2] = nz; k += 3;
        uv[ku++] = s * uScale; uv[ku++] = j / radial;
      }
    }
    for (let i = 0; i < ss.length - 1; i++) for (let j = 0; j < radial; j++) { const a = i * w + j, b = a + w; idx.push(a, a + 1, b + 1, a, b + 1, b); }
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.BufferAttribute(pos, 3));
    g.setAttribute('normal', new THREE.BufferAttribute(nor, 3));
    g.setAttribute('uv', new THREE.BufferAttribute(uv, 2));
    g.setIndex(idx);
    return g;
  }
}

// ---------- scene registry ----------
// membrane potential along the axon (row 0) and the equivalent dendrite (row 1), written every frame by spike.js; 0..1 = -90..+50 mV
W.vTex = new THREE.DataTexture(new Uint8Array(256 * 2 * 4).fill(46), 256, 2); W.vTex.magFilter = W.vTex.minFilter = THREE.LinearFilter; W.vTex.needsUpdate = true; W.vSoma = { value: 0.18 };
export function group(cat) {
  if (!W.groups[cat]) { const g = new THREE.Group(); g.name = cat; W.scene.add(g); W.groups[cat] = g; }
  return W.groups[cat];
}
export function add(obj, id, pickable = true) {
  if (!INFO[id]) throw new Error('No INFO entry for ' + id);
  obj.userData.id = id; group(INFO[id].c).add(obj);
  if (pickable) W.pick.push(obj);
  return obj;
}
export function site(id, pos, look, label, range = 14) {
  if (!W.sites[id]) W.sites[id] = { pos: pos.clone(), look: look.clone() };
  if (label) W.labels.push({ id, text: label === true ? INFO[id].n : label, pos: look.clone(), range });
}
export function tour(name, pos, look, blurb) { W.tour.push({ name, pos: pos.clone(), look: look.clone(), blurb }); }

// ---------- materials ----------
/* One art direction for everything: pull every colour toward a muted, slightly warm "watercolour" palette
   (à la Goodsell) so 180 kinds of thing read as one scene instead of a bag of sweets. */
const _hsl = { h: 0, s: 0, l: 0 };
export function tone(c, k = 1) {
  const col = new THREE.Color(c); col.getHSL(_hsl);
  const s = Math.min(_hsl.s, 0.2 + 0.42 * _hsl.s) * k, l = 0.2 + 0.62 * _hsl.l;
  return col.setHSL(_hsl.h, s, l);
}
/* Solid look: membranes are opaque, lit surfaces. So you can still see inside, the wall facing you opens a round
   window in the middle of the view while you are at a middle distance (cut = [min, max] in µm); close up it is a
   solid surface carrying its proteins, far away it is a solid cell. ?xray=1 restores the old glass shells. */
W.XRAY = new URLSearchParams(location.search).get('xray') === '1' || (new URLSearchParams(location.search).get('xray') === null && localStorage.getItem('neXray') === '1');
W.uRes = { value: new THREE.Vector2(1400, 850) };
W.uOpen = { value: 0 }; // 1 while riding a motor: the window stays open even right at the membrane
const CUTHEAD = 'uniform vec2 uRes; uniform float uOpen; float cutEdge = 0.0;\n';
const cutCode = (c) => c ? cutBody(c) : cutBody([0, 1e6], true);
const cutBody = (c, rideOnly) => `{ float cd = length(vViewPosition); vec2 sc = gl_FragCoord.xy / uRes - 0.5; sc.x *= uRes.x / uRes.y; float rr = length(sc);
  float R = 0.4 * max(uOpen, ${rideOnly ? '0.0' : '1.0'} * smoothstep(${(c[0] * .6).toFixed(3)}, ${c[0].toFixed(3)}, cd)) * (1.0 - smoothstep(${(c[1] * .75).toFixed(3)}, ${c[1].toFixed(3)}, cd));
  if (gl_FrontFacing || uOpen > 0.5) { if (rr < R) discard; cutEdge = R > 0.02 ? smoothstep(R + 0.014, R + 0.002, rr) : 0.0; } }\n`;
const CUTTAIL = 'if (!gl_FrontFacing) gl_FragColor.rgb *= 0.62; gl_FragColor.rgb = mix(gl_FragColor.rgb, gl_FragColor.rgb * 0.5 + vec3(0.42, 0.38, 0.33), cutEdge);\n';
function solidify(m, sh, cut) {
  sh.uniforms.uRes = W.uRes; sh.uniforms.uOpen = W.uOpen;
  sh.fragmentShader = sh.fragmentShader.replace('#include <common>', '#include <common>\n' + CUTHEAD)
    .replace('#include <clipping_planes_fragment>', '#include <clipping_planes_fragment>\n' + cutCode(cut))
    .replace('#include <dithering_fragment>', '#include <dithering_fragment>\n' + CUTTAIL);
}
const makeSolid = (m) => { m.transparent = false; m.depthWrite = true; m.opacity = 1; m.side = THREE.DoubleSide; m.envMapIntensity = 0.3; m.roughness = Math.max(m.roughness, 0.7); return m; };

/* Organic micro-relief: two octaves of analytic wave noise in world space bend the shading normal, so
   membranes, filaments and cell bodies read as soft, slightly pebbled biological surfaces instead of plastic. */
export function organic(m, amp = 0.5, freq = 9, cut = null, shell = false) {
  if (shell) makeSolid(m);
  m.onBeforeCompile = (sh) => {
    if (shell) solidify(m, sh, cut);
    sh.vertexShader = sh.vertexShader.replace('#include <common>', '#include <common>\nvarying vec3 vWP;')
      .replace('#include <begin_vertex>', `#include <begin_vertex>
        #ifdef USE_INSTANCING
          vWP = (modelMatrix * instanceMatrix * vec4(transformed, 1.0)).xyz;
        #else
          vWP = (modelMatrix * vec4(transformed, 1.0)).xyz;
        #endif`);
    sh.fragmentShader = sh.fragmentShader.replace('#include <common>', `#include <common>
      varying vec3 vWP;
      vec3 wgrad(vec3 p) { vec3 g = vec3(0.0);
        g += vec3(0.80, 0.36, -0.48) * cos(dot(p, vec3(0.80, 0.36, -0.48)) + 1.3); g += vec3(-0.42, 0.87, 0.26) * cos(dot(p, vec3(-0.42, 0.87, 0.26)) + 4.1);
        g += vec3(0.33, -0.21, 0.92) * cos(dot(p, vec3(0.33, -0.21, 0.92)) + 0.4); g += vec3(-0.71, -0.62, -0.33) * cos(dot(p, vec3(-0.71, -0.62, -0.33)) + 2.6);
        g += vec3(0.15, 0.55, 0.82) * cos(dot(p, vec3(0.15, 0.55, 0.82)) + 5.2); g += vec3(0.93, -0.30, 0.21) * cos(dot(p, vec3(0.93, -0.30, 0.21)) + 3.3); return g; }`)
      .replace('#include <normal_fragment_maps>', `#include <normal_fragment_maps>
        { vec3 P = vWP * ${freq.toFixed(2)}; float fw = length(fwidth(P));
          float k1 = clamp(1.4 - fw * 0.9, 0.0, 1.0), k2 = clamp(1.4 - fw * 3.6, 0.0, 1.0);
          vec3 g = wgrad(P) * k1 + 0.55 * wgrad(P * 4.1 + 7.0) * k2 + 0.3 * wgrad(P * 13.0 + 3.0) * clamp(1.4 - fw * 11.0, 0.0, 1.0);
          vec3 gv = mat3(viewMatrix) * g; gv -= dot(gv, normal) * normal;
          normal = normalize(normal - gv * ${(amp * 0.16).toFixed(3)});
          float ndv = abs(dot(normal, normalize(vViewPosition))), fr = pow(1.0 - ndv, 2.2);
          #ifdef ORG_SHELL
            diffuseColor.a = clamp(diffuseColor.a * (0.35 + 2.0 * fr), 0.0, 0.9);
            totalEmissiveRadiance += diffuseColor.rgb * fr * 0.12;
          #else
            totalEmissiveRadiance += diffuseColor.rgb * (fr * 0.3 + 0.05) + vec3(0.5, 0.7, 1.0) * fr * fr * 0.06;
            diffuseColor.rgb *= 0.72 + 0.28 * ndv;
          #endif
        }`);
    if (m.transparent && !m.depthWrite) sh.fragmentShader = '#define ORG_SHELL\n' + sh.fragmentShader;
  };
  m.customProgramCacheKey = () => 'org' + amp + '_' + freq + (m.transparent && !m.depthWrite) + (shell ? 's' + (cut || '') : '');
  return m;
}
export function solid(color, o = {}) {
  return organic(new THREE.MeshStandardMaterial(Object.assign({ color: tone(color), roughness: 0.6, metalness: 0.02, envMapIntensity: 0.6, vertexColors: false }, o)), 0.45, 14);
}
export function soft(color, opacity, o = {}) {
  const cut = o.cut; delete o.cut;
  const shell = !W.XRAY && opacity >= 0.2 && cut !== false;
  const m = new THREE.MeshStandardMaterial(Object.assign({ color: tone(color), roughness: 0.5, metalness: 0, envMapIntensity: 0.12, transparent: true, opacity, side: THREE.DoubleSide, depthWrite: false }, o));
  return organic(m, 0.6, 7, shell ? cut || [1.4, 13] : null, shell);
}
/* Lipid-bilayer material: translucent with fresnel rim, close-up lipid grain,
   and per-pixel CSG ("sub" cones are cut out; "ell" cuts everything inside the soma ellipsoid) so that
   soma, neurites and spines join into one continuous membrane. */
export function membraneMat(color, o = {}) {
  const sub = o.sub || [], n = sub.length;
  const volt = o.pulse ? 0 : o.volt ?? -1; // membrane-potential glow: 0 axon, 1 dendrites (by distance from soma), 2 soma
  const m = new THREE.MeshStandardMaterial({ color: tone(color), roughness: 0.62, metalness: 0, envMapIntensity: 0.12, transparent: true, opacity: o.opacity ?? 0.3, side: THREE.DoubleSide, depthWrite: false, vertexColors: !!o.vertexColors });
  const shell = !W.XRAY; if (shell) makeSolid(m);
  m.onBeforeCompile = (sh) => {
    if (n) { sh.uniforms.uSA = { value: sub.map(s => new THREE.Vector4(s.a.x, s.a.y, s.a.z, s.ra)) }; sh.uniforms.uSB = { value: sub.map(s => new THREE.Vector4(s.b.x, s.b.y, s.b.z, s.rb)) }; }
    if (o.ell) { sh.uniforms.uEC = { value: o.ell.c }; sh.uniforms.uER = { value: o.ell.r }; }
    if (volt >= 0) { sh.uniforms.uVT = { value: W.vTex }; sh.uniforms.uVL = { value: o.vlen || 100 }; sh.uniforms.uVS = W.vSoma; }
    sh.vertexShader = sh.vertexShader.replace('#include <common>', '#include <common>\nvarying vec3 vW; varying float vU;')
      .replace('#include <begin_vertex>', '#include <begin_vertex>\nvW = (modelMatrix*vec4(transformed,1.0)).xyz; vU = uv.x;');
    let head = 'varying vec3 vW; varying float vU;\n';
    if (n) head += `uniform vec4 uSA[${n}]; uniform vec4 uSB[${n}];\n`;
    if (o.ell) head += 'uniform vec3 uEC; uniform vec3 uER;\n';
    if (volt >= 0) head += 'uniform sampler2D uVT; uniform float uVL; uniform float uVS;\n';
    let cut = '';
    if (n) cut += `for(int i=0;i<${n};i++){ vec3 ab=uSB[i].xyz-uSA[i].xyz; float l2=dot(ab,ab); float t=l2>1e-8?clamp(dot(vW-uSA[i].xyz,ab)/l2,0.,1.):0.; if(length(vW-(uSA[i].xyz+ab*t))<mix(uSA[i].w,uSB[i].w,t)) discard; }\n`;
    if (o.ell) cut += 'vec3 qe=(vW-uEC)/uER; if(dot(qe,qe)<1.0) discard;\n';
    const tail = `
      float fr = pow(1.0-abs(dot(normalize(vNormal), normalize(vViewPosition))), 2.0);
      gl_FragColor.a = mix(gl_FragColor.a, min(1.0, gl_FragColor.a*2.6), fr);
      float dd = length(vViewPosition); float kk = 1.0 - smoothstep(0.08, 0.9, dd);
      vec3 ff = fract(vW*70.0)-0.5; float dots = smoothstep(0.48,0.18,length(ff));
      gl_FragColor.rgb *= 1.0 + kk*(dots*1.1-0.35); gl_FragColor.a = mix(gl_FragColor.a, 0.9, kk*dots*0.55);
      ${volt >= 0 ? `float vm = ${volt === 2 ? 'uVS' : `texture2D(uVT, vec2(clamp(vU/uVL, 0.002, 0.998), ${volt ? '0.75' : '0.25'})).r`};
      float dep = smoothstep(0.2, 0.72, vm), hyp = smoothstep(0.165, 0.09, vm);
      float dp = smoothstep(0.3, 0.75, vm); gl_FragColor.rgb = mix(gl_FragColor.rgb, vec3(1.0,0.6,0.2), dp*0.55) + vec3(0.45,0.2,0.03)*dp*dp + vec3(0.03,0.08,0.35)*hyp*0.4; gl_FragColor.a = min(1.0, gl_FragColor.a + dep*0.1 + hyp*0.05);` : ''}
    `;
    sh.fragmentShader = sh.fragmentShader.replace('#include <common>', '#include <common>\n' + head)
      .replace('#include <clipping_planes_fragment>', '#include <clipping_planes_fragment>\n' + cut)
      .replace('#include <dithering_fragment>', '#include <dithering_fragment>\n' + tail);
    if (shell) solidify(m, sh, o.cut === undefined ? [1.2, 10] : o.cut);
  };
  m.customProgramCacheKey = () => 'mem' + (shell ? 's' + (o.cut === undefined ? '' : o.cut) : '') + n + (o.ell ? 'e' : '') + 'v' + volt + '_' + (o.vlen || 0) + (o.vertexColors ? 'v' : '');
  return m;
}

// ---------- instancing ----------
let PGEO = null;
export function setGeos(g) { PGEO = g; }
const cols = new Map();
export function put(id, p, q, s = 1, geoKey) {
  const info = INFO[id]; if (!info) throw new Error('No INFO entry for ' + id);
  const gk = geoKey || info.g; if (!PGEO[gk]) throw new Error('No geometry ' + gk + ' for ' + id);
  const key = id + '|' + gk;
  let c = cols.get(key); if (!c) { c = { id, gk, a: [] }; cols.set(key, c); }
  if (typeof s === 'number') c.a.push(p.x, p.y, p.z, q.x, q.y, q.z, q.w, s, s, s); else c.a.push(p.x, p.y, p.z, q.x, q.y, q.z, q.w, s.x, s.y, s.z);
  if (!W.sites[id]) {
    const R = PGEO[gk].boundingSphere.radius * (typeof s === 'number' ? s : Math.max(s.x, s.y, s.z));
    const d = V3(1, 0.3, 0.2).normalize().applyQuaternion(q);
    W.sites[id] = { pos: p.clone().addScaledVector(d, Math.max(R * 4.5, 0.1)), look: p.clone() };
  }
}
const mats = new Map();
/* Molecule material: PBR + image-based light, plus a soft view-dependent rim and a cavity-darkening term
   (vertex colours carry baked ambient occlusion and per-chain tints for the PDB-derived surfaces). */
export const uRim = { value: 0.55 };
export function molecular(m) {
  m.onBeforeCompile = (sh) => {
    sh.uniforms.uRim = uRim;
    sh.vertexShader = sh.vertexShader.replace('#include <common>', '#include <common>\nvarying vec3 vLoc; varying mat3 vL2V;')
      .replace('#include <begin_vertex>', `#include <begin_vertex>
        vLoc = position;
        #ifdef USE_INSTANCING
          vL2V = normalMatrix * mat3(instanceMatrix);
        #else
          vL2V = normalMatrix;
        #endif`);
    sh.fragmentShader = sh.fragmentShader.replace('#include <common>', `#include <common>
      uniform float uRim; varying vec3 vLoc; varying mat3 vL2V;
      vec3 h33(vec3 p){ p = fract(p * vec3(.1031, .1030, .0973)); p += dot(p, p.yxz + 33.33); return fract((p.xxy + p.yxx) * p.zyx); }`)
      // atom-scale relief: each fragment leans towards the nearest of a jittered lattice of ~0.45 nm "atoms"
      .replace('#include <normal_fragment_maps>', `#include <normal_fragment_maps>
        float atomK = 0.0, atomD = 0.0;
        {
          vec3 P = vLoc / ${(0.00135).toFixed(5)}; float fw = length(fwidth(P)); atomK = clamp(1.2 - fw * 1.6, 0.0, 1.0);
          if (atomK > 0.0) {
            vec3 b = floor(P - 0.5), best = vec3(0.0); float bd = 9.0;
            for (int i = 0; i < 8; i++) { vec3 o = vec3(float(i & 1), float((i >> 1) & 1), float((i >> 2) & 1)); vec3 c = b + o + 0.5 + (h33(b + o) - 0.5) * 0.7; vec3 d = P - c; float l = dot(d, d); if (l < bd) { bd = l; best = d; } }
            atomD = sqrt(bd); vec3 nb = normalize(vL2V * best);
            if (dot(nb, normal) < 0.0) nb = reflect(nb, normal);
            normal = normalize(mix(normal, nb, 0.42 * atomK));
          }
        }`)
      .replace('#include <opaque_fragment>', `
        float ndv = clamp(dot(normalize(normal), normalize(vViewPosition)), 0.0, 1.0);
        float rim = pow(1.0 - ndv, 3.0);
        outgoingLight *= 1.0 - atomK * 0.38 * smoothstep(0.35, 0.8, atomD);
        outgoingLight += diffuseColor.rgb * rim * uRim * 1.2 + vec3(0.55, 0.75, 1.0) * rim * rim * uRim * 0.25;
        outgoingLight *= mix(0.7, 1.0, smoothstep(0.0, 0.55, ndv));
        #include <opaque_fragment>`);
  };
  m.customProgramCacheKey = () => 'mol';
  return m;
}
export function matFor(id) {
  if (mats.has(id)) return mats.get(id);
  const i = INFO[id], op = i.op ?? 1;
  const m = new THREE.MeshStandardMaterial({ color: i.raw ? new THREE.Color(i.col) : tone(i.col ?? 0xffffff, i.em ? 1.5 : 1), vertexColors: true, roughness: i.rough ?? 0.62, metalness: 0.0, envMapIntensity: op < 1 ? 0.15 : 0.8, transparent: op < 1, opacity: op, depthWrite: op >= 0.8, side: op < 1 ? THREE.DoubleSide : THREE.FrontSide });
  if (i.em) { m.emissive = new THREE.Color(i.col); m.emissiveIntensity = i.em; }
  if (op >= 1) molecular(m);
  mats.set(id, m); return m;
}
/* Instances of PDB-derived molecules get two levels of detail: the full surface close to the camera,
   a ~200-triangle version further out, and nothing once they are smaller than a pixel. */
const BIG = new THREE.Sphere(V3(), 1e5);
export function finishInstances() {
  const M = new THREE.Matrix4(), P = V3(), Qq = new THREE.Quaternion(), S = V3();
  W.lods = W.lods || [];
  for (const c of cols.values()) {
    const n = c.a.length / 10, a = c.a, geo = PGEO[c.gk], lo = geo.userData.lo;
    if (lo) {
      const mat = new Float32Array(n * 16), pos = new Float32Array(n * 3); let sc = 0;
      for (let i = 0; i < n; i++) { const o = i * 10; P.set(a[o], a[o + 1], a[o + 2]); Qq.set(a[o + 3], a[o + 4], a[o + 5], a[o + 6]); S.set(a[o + 7], a[o + 8], a[o + 9]); M.compose(P, Qq, S).toArray(mat, i * 16); pos.set([a[o], a[o + 1], a[o + 2]], i * 3); sc = Math.max(sc, a[o + 7]); }
      const capHi = Math.min(n, 500), mh = new THREE.InstancedMesh(geo, matFor(c.id), capHi), ml = new THREE.InstancedMesh(lo, matFor(c.id), n);
      for (const m of [mh, ml]) { m.count = 0; m.frustumCulled = false; m.boundingSphere = BIG; add(m, c.id); }
      W.lods.push({ hi: mh, lo: ml, mat, pos, n, capHi, r: geo.boundingSphere.radius * sc });
    } else {
      const mesh = new THREE.InstancedMesh(geo, matFor(c.id), n);
      for (let i = 0; i < n; i++) { const o = i * 10; P.set(a[o], a[o + 1], a[o + 2]); Qq.set(a[o + 3], a[o + 4], a[o + 5], a[o + 6]); S.set(a[o + 7], a[o + 8], a[o + 9]); mesh.setMatrixAt(i, M.compose(P, Qq, S)); }
      mesh.instanceMatrix.needsUpdate = true; mesh.computeBoundingSphere(); mesh.frustumCulled = false;
      add(mesh, c.id);
    }
    W.stats.molecules += n;
  }
  W.stats.kinds = new Set([...cols.values()].map(c => c.id)).size;
  cols.clear();
}
let lodCur = 0;
export function updateLOD(cam, budget = 30000) {
  const L = W.lods; if (!L || !L.length) return;
  let done = 0, guard = 0; const cx = cam.x, cy = cam.y, cz = cam.z;
  while (done < budget && guard++ < L.length) {
    const e = L[lodCur]; lodCur = (lodCur + 1) % L.length; done += e.n + 200;
    const dHi = e.r * 24, dHi2 = dHi * dHi, dCull = e.r * 1500, dC2 = dCull * dCull, ah = e.hi.instanceMatrix.array, al = e.lo.instanceMatrix.array, { mat, pos, n, capHi } = e;
    let nh = 0, nl = 0;
    for (let i = 0; i < n; i++) {
      const j = i * 3, dx = pos[j] - cx, dy = pos[j + 1] - cy, dz = pos[j + 2] - cz, d2 = dx * dx + dy * dy + dz * dz;
      if (d2 > dC2) continue;
      const src = i * 16;
      if (d2 < dHi2 && nh < capHi) { const o = nh++ * 16; for (let k = 0; k < 16; k++) ah[o + k] = mat[src + k]; }
      else { const o = nl++ * 16; for (let k = 0; k < 16; k++) al[o + k] = mat[src + k]; }
    }
    e.hi.count = nh; e.lo.count = nl; e.hi.instanceMatrix.needsUpdate = true; e.lo.instanceMatrix.needsUpdate = true;
  }
}

// ---------- geometry helpers ----------
export function somaSurf(dir) {
  const d = dir.clone().normalize(), r = W.soma.r, k = 1 / Math.sqrt((d.x / r.x) ** 2 + (d.y / r.y) ** 2 + (d.z / r.z) ** 2);
  const p = W.soma.c.clone().addScaledVector(d, k), q = p.clone().sub(W.soma.c);
  return { p, n: V3(q.x / (r.x * r.x), q.y / (r.y * r.y), q.z / (r.z * r.z)).normalize() };
}
export function ellipsoid(p) { const r = W.soma.r, c = W.soma.c; return ((p.x - c.x) / r.x) ** 2 + ((p.y - c.y) / r.y) ** 2 + ((p.z - c.z) / r.z) ** 2; }
const _ab = V3(), _ap = V3();
export function segDist(p, a, b) {
  _ab.subVectors(b, a); _ap.subVectors(p, a); const l2 = _ab.lengthSq(); const t = l2 > 1e-9 ? clamp(_ap.dot(_ab) / l2, 0, 1) : 0;
  return _ap.addScaledVector(_ab, -t).length();
}
export function inCone(p, s) {
  _ab.subVectors(s.b, s.a); _ap.subVectors(p, s.a); const l2 = _ab.lengthSq(); const t = l2 > 1e-9 ? clamp(_ap.dot(_ab) / l2, 0, 1) : 0;
  return _ap.addScaledVector(_ab, -t).length() < s.ra + (s.rb - s.ra) * t;
}
// closed flattened sac from a parametric surface f(u,v)->{p,n}
export function sheetGeo(f, nu, nv, th) {
  const pos = [], idx = [], w = nu + 1, N = w * (nv + 1);
  for (const sgn of [1, -1]) for (let j = 0; j <= nv; j++) for (let i = 0; i <= nu; i++) {
    const u = i / nu, v = j / nv, o = f(u, v);
    const e = Math.min(u, 1 - u, v, 1 - v), k = Math.sqrt(clamp(e * 12, 0, 1));
    pos.push(o.p.x + o.n.x * th * 0.5 * sgn * k, o.p.y + o.n.y * th * 0.5 * sgn * k, o.p.z + o.n.z * th * 0.5 * sgn * k);
  }
  for (let j = 0; j < nv; j++) for (let i = 0; i < nu; i++) {
    const a = j * w + i, b = a + 1, c = a + w, d = c + 1;
    idx.push(a, b, d, a, d, c); idx.push(N + a, N + d, N + b, N + a, N + c, N + d);
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3)); g.setIndex(idx);
  // weld the rim: top and bottom rims coincide (k=0), so merge normals by recomputing on shared positions
  g.computeVertexNormals();
  return g;
}

// ---------- where am I? ----------
const cap = (s) => s[0].toUpperCase() + s.slice(1);
export function locate(p) {
  const out = { key: 'ecs', name: 'Extracellular space', crowd: 0, cap: null, sph: null, ex: null };
  let bm = null, bd = 1e9;
  for (const m of W.mitos) { const d = segDist(p, m.a, m.b) - m.r; if (d < bd) { bd = d; bm = m; } }
  if (bm && bd < 3) out.ex = bm;
  if (p.distanceTo(W.nuc.c) < W.nuc.r) {
    out.crowd = 2;
    if (p.distanceTo(W.nucleolus.c) < W.nucleolus.r) { out.key = 'nucleolus'; out.name = 'Nucleolus (ribosome factory)'; }
    else { out.key = 'nucleus'; out.name = 'Nucleoplasm — inside the nucleus'; }
    return out;
  }
  if (bd < 0) { out.key = 'mito'; out.name = 'Mitochondrial matrix'; return out; }
  const e = ellipsoid(p);
  if (e < 1) {
    out.crowd = 1; out.key = 'soma'; out.name = e > 0.86 ? (W.CELL === 'pyr' ? 'Soma — cortical cytoplasm' : W.CT.soma + ' — under the membrane') : 'Soma — cytoplasm';
    for (const g of W.golgi) if (p.distanceTo(g.c) < g.r) out.name = 'Soma — Golgi apparatus';
    const dn = p.clone().sub(W.nuc.c), dl = dn.length();
    if (dl < 7.6) { dn.normalize(); for (const pt of W.erPatches) if (dn.dot(pt.dir) > pt.cos) out.name = 'Soma — rough ER (Nissl body)'; if (dl < 5.3) out.name = 'Soma — perinuclear cytoplasm'; }
    return out;
  }
  for (const sp of W.spines) {
    const d = p.distanceTo(sp.headC), neck = segDist(p, sp.base, sp.headC) < 0.16 * sp.sc;
    if (d < sp.headR || neck) {
      out.key = 'spine'; out.crowd = 1; out.sph = { c: sp.headC, r: sp.headR * 0.92 }; out.cap = { a: sp.base, b: sp.headC, r: 0.12 * sp.sc };
      out.name = (sp.type === 'filopodium' ? 'Dendritic filopodium' : cap(sp.type) + ' spine ' + (d < sp.headR ? 'head' : 'neck')) + (sp.post ? ' (downstream neuron)' : '');
      return out;
    }
  }
  for (const b of W.boutons) {
    if (p.distanceTo(b.c) < b.r) {
      const y = p.clone().sub(b.az).dot(b.axis);
      if (y > 0) { out.key = 'bouton'; out.crowd = 1; out.sph = { c: b.c, r: b.r * 0.9 }; out.name = b.kind === 'gaba' ? 'GABAergic (inhibitory) bouton' : 'Glutamatergic presynaptic bouton'; return out; }
    }
    const l = p.clone().sub(b.az), y = l.dot(b.axis);
    if (y < 0.01 && y > -0.09 && l.addScaledVector(b.axis, -y).length() < 0.7) { out.key = 'cleft'; out.name = 'Synaptic cleft (~20 nm wide)'; return out; }
  }
  let bn = null, bi = 0, b2 = 1e9;
  for (const nr of W.neurites) for (let i = 0; i < nr.S.length; i++) { const d = p.distanceToSquared(nr.S[i].p); if (d < b2) { b2 = d; bn = nr; bi = i; } }
  if (bn) {
    const d = Math.sqrt(b2), a = bn.S[bi], s = a.s;
    if (d < a.r) {
      out.crowd = 1; out.key = bn.kind; out.cap = { a: bn.S[Math.max(0, bi - 4)].p, b: bn.S[Math.min(bn.n, bi + 4)].p, r: a.r * 0.9 };
      if (bn.kind === 'axon') {
        const ax = W.axon; out.name = 'Axon — unmyelinated pre-terminal segment';
        if (s < 7.5) out.name = 'Axon hillock'; else if (s < ax.ais[1]) out.name = 'Axon initial segment (AIS)';
        ax.internodes.forEach((n, k) => { if (s >= n[0] && s <= n[1]) out.name = 'Axon — myelinated internode ' + (k + 1); else if (k && s < n[0] && s > ax.internodes[k - 1][1]) out.name = 'Node of Ranvier'; });
      } else if (bn.kind === 'cilium') { out.name = 'Primary cilium'; out.crowd = 0; }
      else if (bn.kind === 'terminal') out.name = 'Axon terminal branch';
      else out.name = bn.label || 'Dendrite';
      return out;
    }
    if (bn.kind === 'axon' && d < 1.36 && W.axon.internodes.some(n => s > n[0] && s < n[1])) { out.key = 'myelin'; out.name = 'Myelin sheath'; return out; }
  }
  if (W.oligo && p.distanceTo(W.oligo.c) < W.oligo.r) { out.key = 'oligo'; out.name = 'Oligodendrocyte cell body'; }
  return out;
}
