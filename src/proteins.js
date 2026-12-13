// Procedural low-poly molecular shapes. Coordinates are in nanometres; NM converts to world units.
// Membrane proteins: +Y points out of the cytosol (extracellular / lumen) unless noted, origin at mid-bilayer.
import * as THREE from 'three';
import { V3, TAU, prep, merge } from './world.js';

export const NM = 0.003;
const ICO = [0, 1, 2, 3].map(d => new THREE.IcosahedronGeometry(1, d));
function S(list, detail = 1) {
  return list.map(([x, y, z, r, c]) => { const g = ICO[detail].clone(); g.scale(r, r, r); g.translate(x, y, z); return prep(g, c); });
}
function C(a, b, r, c, seg = 6) {
  const A = V3(...a), B = V3(...b), h = A.distanceTo(B), g = new THREE.CylinderGeometry(r, r, h, seg, 1, false);
  g.translate(0, h / 2, 0); g.applyQuaternion(new THREE.Quaternion().setFromUnitVectors(V3(0, 1, 0), B.clone().sub(A).normalize())); g.translate(A.x, A.y, A.z);
  return [prep(g, c)];
}
function ring(n, R, r, y = 0, ph = 0, c, alt) {
  const o = []; for (let i = 0; i < n; i++) { const a = ph + i / n * TAU; o.push([R * Math.cos(a), y, R * Math.sin(a), r, alt !== undefined && i % 2 ? alt : c]); } return o;
}
function chain(pts, r, c, alt) { return pts.map((p, i) => [p[0], p[1], p[2], r, alt !== undefined && i % 2 ? alt : c]); }
function fib(n) { const o = []; for (let i = 0; i < n; i++) { const y = 1 - 2 * (i + 0.5) / n, s = Math.sqrt(1 - y * y), a = i * 2.39996; o.push([s * Math.cos(a), y, s * Math.sin(a)]); } return o; }
function torus(R, t, y, c, seg = 24) { const g = new THREE.TorusGeometry(R, t, 6, seg); g.rotateX(Math.PI / 2); g.translate(0, y, 0); return [prep(g, c)]; }
function mk(...parts) { const g = merge(parts.flat()); g.scale(NM, NM, NM); g.computeBoundingSphere(); return g; }
function unit(g) { g = prep(g); g.computeBoundingSphere(); return g; }
const tetra = (d, r) => [[d, d, d, r], [-d, -d, d, r, .8], [-d, d, -d, r, .85], [d, -d, -d, r, .92]];

export const PGEO = {};
const G = PGEO;
// generic unit shapes (world units)
G.sph = unit(new THREE.IcosahedronGeometry(1, 3));
G.sphLo = unit(new THREE.IcosahedronGeometry(1, 1));
G.cyl = unit(new THREE.CylinderGeometry(1, 1, 1, 7, 1, false));
G.disc = unit(new THREE.CylinderGeometry(1, 1, 1, 20, 1, false));
G.ring = unit((() => { const g = new THREE.TorusGeometry(1, 0.014, 5, 40); g.rotateX(Math.PI / 2); return g; })());
G.loop = unit((() => { const g = new THREE.TorusGeometry(1, 0.075, 6, 28); g.rotateX(Math.PI / 2); return g; })());
G.blob = unit(merge(S([[0, 0, 0, .8], [.5, .3, .1, .55], [-.45, .2, .35, .5], [.1, -.5, -.3, .55], [-.2, .45, -.45, .5], [.3, -.2, .55, .45]], 2)));
G.capsule = unit((() => { const g = new THREE.CapsuleGeometry(0.5, 1.6, 6, 12); return g; })());

// ---- cytosol ----
G.actin_g = mk(S([[-1.3, 0, 0, 2.3], [1.6, .6, 0, 2.1, .8], [.2, -1.8, .5, 1.5, .9]]));
G.tubulin = mk(S([[0, -2, 0, 2.5], [0, 2, 0, 2.5, .62]]));
G.gapdh = mk(S(tetra(2, 2.7)));
G.enolase = mk(S([[-2.2, 0, 0, 2.8], [2.2, 0, 0, 2.8, .8]]));
G.aldolase = mk(S([[2.3, 2.3, 0, 2.6], [-2.3, 2.3, 0, 2.6, .8], [-2.3, -2.3, 0, 2.6], [2.3, -2.3, 0, 2.6, .8]]));
G.pk = mk(S([[2.2, 3, 0, 2.9], [-2.2, 3, 0, 2.9, .8], [2.2, -3, 0, 2.9, .8], [-2.2, -3, 0, 2.9], [0, 0, 1.5, 2.2, .9]]));
G.pgk = mk(S([[-2, 0, 0, 2.3], [2, 0, 0, 2.3, .8], [0, .6, 0, 1.2, .9]]));
G.tpi = mk(S([[-1.6, 0, 0, 2.1], [1.6, 0, 0, 2.1, .8]]));
G.ldh = mk(S(tetra(2.1, 2.8)));
G.ckb = mk(S([[-2, 0, .5, 2.5], [2, 0, -.5, 2.5, .8]]));
G.hsp90 = mk(S([[-1, 5, 0, 2.2], [1, 5, 0, 2.2, .8], [-2, 1.5, 0, 2.2], [2, 1.5, 0, 2.2, .8], [-3.6, -2.5, 0, 2.4], [3.6, -2.5, 0, 2.4, .8]]));
G.hsc70 = mk(S([[0, 2, 0, 2.5], [.5, -2, 0, 2.1, .75], [0, 0, 0, 1.2, .9]]));
G.tric = mk(S([...ring(8, 5.2, 2.5, 2.7), ...ring(8, 5.2, 2.5, -2.7, Math.PI / 8, .75)]), S([...ring(8, 3.5, 1.8, 6, 0, .9), ...ring(8, 3.5, 1.8, -6, 0, .9)], 0));
G.proteasome = mk(S([...ring(7, 4, 2.3, 1.6, 0, .7), ...ring(7, 4, 2.3, -1.6, .2, .7), ...ring(7, 4, 2.3, 4.8, .2), ...ring(7, 4, 2.3, -4.8)], 0),
  S([[0, 9, 0, 4, .85], [2.5, 12, 1, 3.2, .8], [-2, 13, -1, 3, .9], [0, 15.5, 0, 2.5, .75], [0, -9, 0, 4, .85], [-2.5, -12, 1, 3.2, .8], [2, -13, -1, 3, .9], [0, -15.5, 0, 2.5, .75]]));
const RIBO = [[0, -3, 0, 9], [6, -5, 3, 6.5], [-6, -5, -2, 6.5], [2, -7, -6, 6], [-3, -8, 5, 6], [0, 3, -8, 4, .9], [0, 6, 1, 7, .68], [5, 8, 0, 5, .68], [-5, 8, 2, 5, .68], [0, 11, -3, 4.5, .68]];
G.ribosome = mk(S(RIBO));
G.riboLo = mk(S(RIBO.slice(0, 5).concat(RIBO.slice(6, 9)), 0));
G.calmodulin = mk(S([[0, 2.6, 0, 1.6], [0, -2.6, 0, 1.6, .8]]), C([0, -1.5, 0], [0, 1.5, 0], .5));
G.camkii = mk(S([...ring(6, 3.2, 1.8, 1.6), ...ring(6, 3.2, 1.8, -1.6, Math.PI / 6, .85), ...ring(6, 8, 2.3, 4, 0, .62), ...ring(6, 8, 2.3, -4, Math.PI / 6, .62)]));
G.p1433 = mk(S([[-1.8, 1, 0, 2.2], [1.8, 1, 0, 2.2, .8], [-1.2, -1.5, 0, 1.6], [1.2, -1.5, 0, 1.6, .8]]));
G.ubiquitin = mk(S([[0, 0, 0, 1.5], [1.6, .8, 0, .7, .8]]));
G.cofilin = mk(S([[0, 0, 0, 1.6], [1, 1, .5, 1, .85]]));
G.profilin = mk(S([[0, 0, 0, 1.5], [-1.1, .6, 0, .9, .85]]));
G.eef1a = mk(S([[0, 2, 0, 2.1], [1.5, -1, 0, 1.8, .8], [-1.5, -1.5, .5, 1.7, .9]]));
G.cypa = mk(S([[0, 0, 0, 1.7], [.8, .9, .8, 1.1, .85]]));
G.uchl1 = mk(S([[0, 0, 0, 1.8], [-1, .8, -.8, 1.1, .85]]));
G.ferritin = mk(S(fib(12).map((d, i) => [d[0] * 4.3, d[1] * 4.3, d[2] * 4.3, 2.7, i % 2 ? .8 : 1])));
G.synuclein = mk(S(chain([[0, 0, 0], [1.4, .8, 0], [2.6, -.2, .8], [3.8, .8, 1.2], [5, 0, .4], [6.2, .9, -.3]], .95, 1, .85)));
G.trna = mk(C([0, 0, 0], [0, 6, 0], 1), C([0, 0, 0], [5, 0, 0], 1, .85), S([[0, 6, 0, 1.2], [5, 0, 0, 1.2, .85], [0, 0, 0, 1.1]]));
G.clathrin = mk(S([[0, 1, 0, 1.4]]), ...[0, 1, 2].flatMap(k => { const a = k / 3 * TAU, b = a + 1.0, e = [Math.cos(a) * 8, -1.5, Math.sin(a) * 8], f = [e[0] + Math.cos(b) * 7, -4, e[2] + Math.sin(b) * 7]; return [C([0, 1, 0], e, .7), C(e, f, .6, .85), S([[f[0], f[1], f[2], 1.4, .8]])]; }));
G.ccv = mk(S([[0, 0, 0, 20, 0xe9e2c8]], 2), ...(() => { const v = fib(12).map(d => d.map(x => x * 31)); const o = []; for (let i = 0; i < 12; i++) for (let j = i + 1; j < 12; j++) { const d = Math.hypot(v[i][0] - v[j][0], v[i][1] - v[j][1], v[i][2] - v[j][2]); if (d < 38) o.push(C(v[i], v[j], 1.4, 0xffa94d, 4)); } return o; })());
// ---- cytoskeleton-associated ----
G.tau = mk(S(chain([[0, 0, 0], [.6, 2, .5], [-.4, 4, 0], [.8, 6, -.5], [0, 8.5, .6], [-.8, 11, 0], [.5, 13.5, -.4], [0, 16, .3], [.7, 18.5, 0]], .9, 1, .85), 0));
G.map2 = mk(S(chain(Array.from({ length: 14 }, (_, i) => [Math.sin(i * 1.3) * .8, i * 3, Math.cos(i * .9) * .8]), 1.0, 1, .85), 0));
G.arp23 = mk(S([[0, 0, 0, 2.2], [2.5, 1.5, 0, 2.2, .8], [-1.5, 2, 1, 1.4], [1, -2, 1, 1.4, .9], [-2, -1, -1, 1.3], [0, 1, -2.2, 1.2, .9], [2, -1, -1.8, 1.1]]));
G.ankyrin_g = mk(S([[0, 1.5, 0, 2.2, .9], [0, -2, 0, 3.2], [0, -6, 1, 2.4, .85], [1, -10, 0, 2, .8]]));
G.myosin5 = mk(S([[0, 2.2, -6, 2.6], [0, 2.2, 12, 2.6]]), C([0, 3, -6], [0, 22, 3], 1, .85), C([0, 3, 12], [0, 22, 3], 1, .85), C([0, 22, 3], [0, 48, 3], 1.1, .75), S([[-2, 50, 3, 2.2, .7], [2, 50, 3, 2.2, .7]]));
G.gturc = mk(S(Array.from({ length: 13 }, (_, i) => { const a = i / 13 * TAU; return [9 * Math.cos(a), i * .5, 9 * Math.sin(a), 2.3, i % 2 ? .85 : 1]; })), S([[0, -4, 0, 5.5, .7], [0, -9, 0, 3.5, .65]]));
// ---- nucleus ----
G.nucleosome = mk(S([...ring(4, 2.3, 2.1, 1.3, 0, 0x7fb7ff), ...ring(4, 2.3, 2.1, -1.3, Math.PI / 4, 0x5c8fe0)]), torus(4.6, 1.0, 1.3, 0xffd166, 18), torus(4.6, 1.0, -1.3, 0xffc233, 18), C([4.6, -1.3, 0], [7, -1.3, 7], 1, 0xffc233), C([-4.6, 1.3, 0], [-7, 1.3, -7], 1, 0xffd166));
G.pol2 = mk(S([[0, 0, 0, 4.5], [4, 2, 0, 3.5, .85], [-3.5, 2.5, 1, 3.5, .9], [0, -4, 2, 3, .8], [2, 4.5, -2, 2.5]]), S(chain([[5, -3, 0], [7, -4, .8], [9, -3.5, 0], [11, -4.5, -.8], [13, -4, 0]], .9, .7), 0));
G.spliceosome = mk(S([[0, 0, 0, 5.5], [6, 2, 1, 4.5, .85], [-5, 3, -2, 4.5, .9], [1, -6, 2, 4, .8], [-3, -4, -4, 3.5], [4, 6, -3, 3.5, .75], [-6, -2, 4, 3, .85], [0, 8, 3, 3, .9], [7, -4, -2, 3, .8]]));
G.importin = mk(S(Array.from({ length: 7 }, (_, i) => { const a = i / 7 * 4.2; return [4 * Math.cos(a), i * .5 - 1.5, 4 * Math.sin(a), 1.6, i % 2 ? .85 : 1]; })));
G.hnrnp = mk(S([[-1.5, 0, 0, 1.7], [1.5, .3, 0, 1.7, .8]]), C([-4, -1.6, 0], [4, -1.2, 0], .5, 0xff9e9e));
G.tf = mk(S([[-1.4, 0, 0, 1.5], [1.4, 0, 0, 1.5, .8]]), C([-5, -1.7, 0], [5, -1.7, 0], 1, 0xffd166));
G.cohesin = mk(torus(7, .6, 0, 1, 20), S([[7, 0, 0, 2.1, .8], [8.5, 1.5, 0, 1.6, .7]]));
G.topo2 = mk(S([[-2.5, 2, 0, 3], [2.5, 2, 0, 3, .8], [0, -2.5, 0, 3.2, .9]]));
G.mrnp = mk(S(chain([[0, 0, 0], [2, 1.5, 0], [4, .5, 1.5], [6, 2, 2], [8, 1, .5], [10, 2.5, -1], [12, 1.5, 0], [14, 3, 1]], 1.4, 1, .75), 0));
G.npc = mk(S([...ring(8, 48, 11, 22), ...ring(8, 44, 12, 0, Math.PI / 8, .8), ...ring(8, 48, 11, -22, 0, .9), [0, 0, 0, 16, .55]]),
  ...Array.from({ length: 8 }, (_, i) => { const a = i / 8 * TAU, c = Math.cos(a), s = Math.sin(a); return [C([48 * c, 30, 48 * s], [60 * c, 58, 60 * s], 2.2, .75, 4), C([44 * c, -30, 44 * s], [16 * c, -78, 16 * s], 2, .7, 4)]; }).flat(), S(ring(8, 16, 4, -78, 0, .7), 0));
// ---- membrane proteins ----
const TM = (r, c) => C([0, -2.5, 0], [0, 2.5, 0], r, c, 8);
G.nka = mk(TM(3.2, .8), S([[0, -6, 0, 3.6], [2.5, -10, 1, 3, .85], [-2.5, -9.5, -1, 3, .9], [2, 5, 0, 2.2, .7]]));
G.nav = mk(S([...ring(4, 3.2, 2.9, 0, 0, 1, .82), ...ring(4, 3, 1.5, 3.2, Math.PI / 4, .9), [0, -5, 0, 3, .8], [3, -6.5, 2, 2, .85], [6.5, 6, 0, 2.2, .65]]), C([6, -2, 0], [6, 4, 0], 1, .65));
G.kv = mk(S([...ring(4, 3, 2.6, 0, 0, 1, .82), ...ring(4, 2, 1.9, -6, Math.PI / 4, .8), ...ring(4, 2.4, 2, -10, 0, .65)]));
G.kcnq = mk(S([...ring(4, 3, 2.6, 0, 0, 1, .82), [0, -13, 0, 2.5, .7]]), C([0, -3, 0], [0, -12, 0], 1.5, .8));
G.k2p = mk(S([[-2.2, 0, 0, 2.7], [2.2, 0, 0, 2.7, .8], [0, 4, 0, 2.2, .9]]));
G.cav = mk(S([...ring(4, 3.2, 2.9, 0, 0, 1, .82), [-4, 7, 0, 3.6, .7], [-7, 10, 1, 3, .75], [4, -6, 0, 3, .85], [0, -4.5, 0, 2.4, .9]]));
G.ampar = mk(S([...ring(4, 2.4, 2.2, 0), ...ring(4, 3, 2.4, 6, Math.PI / 4, .85), [-3.5, 12, 0, 2.8, .7], [3.5, 12, 0, 2.8, .7], [-2, 15, 1.5, 2.5, .75], [2, 15, -1.5, 2.5, .75]]), C([5.5, -2.5, 0], [5.5, 3.5, 0], 1.3, .55), C([-5.5, -2.5, 0], [-5.5, 3.5, 0], 1.3, .55), C([0, -2, 0], [1.5, -7, 0], .6, .8));
G.nmdar = mk(S([...ring(4, 2.6, 2.4, 0), ...ring(4, 3.6, 2.9, 6.5, Math.PI / 4, .85), ...ring(4, 3.4, 3.1, 12.5, 0, .7)]), C([0, -2, 0], [2, -11, 0], 1, .8), C([0, -2, 0], [-2, -9, 1], 1, .8));
G.mglur = mk(C([-2.5, -2.5, 0], [-2.5, 2.5, 0], 2), C([2.5, -2.5, 0], [2.5, 2.5, 0], 2, .9), C([-2.5, 2.5, 0], [-3, 7, 0], 1), C([2.5, 2.5, 0], [3, 7, 0], 1), S([[-3.5, 9.5, 0, 2.8, .8], [3.5, 9.5, 0, 2.8, .8], [-3.5, 13.5, 0, 2.8, .7], [3.5, 13.5, 0, 2.8, .7], [1, -5.5, 0, 2.4, .6], [-2, -6.5, 1, 2, .65]]));
G.gpcr = mk(TM(2.3), S([[0, 3.5, 0, 1.5, .85], [0, -6, 0, 2.6, .7], [3, -7.5, 0, 2.3, .6], [-1.5, -9, 1, 1.5, .65]]));
G.gabaa = mk(S([...ring(5, 2.6, 2.1, 0), ...ring(5, 3, 2.3, 4.5, 0, .85), ...ring(5, 3, 2.2, 8.5, Math.PI / 5, .75)]));
G.pmca = mk(TM(3, .8), S([[0, -6, 0, 3.4], [-2.5, -10, 0, 2.8, .85], [2.5, -9, 1, 2.4, .9]]));
G.ncx = mk(TM(3.2, .8), S([[0, -5.5, 0, 3], [2.5, -8, 0, 2.2, .85]]));
G.glut3 = mk(TM(2.4), S([[0, -3.5, 0, 1.6, .85]]));
G.trkb = mk(...[-1.6, 1.6].flatMap((x, i) => [C([x, -2.5, 0], [x, 3.3, 0], .8, .8), S([[x, 5, 0, 1.7, i ? .9 : 1], [x, 8.5, 0, 1.7, i ? .9 : 1], [x * .6, 12, 0, 1.9, i ? .9 : 1], [x, -5.5, 0, 2.3, .8]])]), S([[0, 13.8, 0, 1.9, 0xfff3b0]]));
G.integrin = mk(C([-1.5, -2.5, 0], [-2.5, 14, 0], .9), C([1.5, -2.5, 0], [2.5, 14, 0], .9, .8), S([[-2, 17, 0, 2.8], [2, 17, 0, 2.8, .8], [0, -5, 0, 2.2, .7]]));
G.ncam = mk(C([0, -2.5, 0], [0, 2.5, 0], .8), S(chain(Array.from({ length: 7 }, (_, i) => [Math.sin(i * .5) * 2.5, 4 + i * 3, 0]), 1.6, 1, .85)));
G.caspr = mk(TM(1.2), S([[0, 4, 0, 2.6], [2, 8, 0, 2.2, .8], [-1, 11, 0, 2, .85]]));
G.eaat2 = mk(S([...ring(3, 2.8, 2.8, 0), ...ring(3, 3.4, 1.8, 3, Math.PI / 3, .8), [0, -2.5, 0, 2.2, .7]]));
const NL = 0x7fd4ff, NX = 0xffd27f;
G.nrx_nlgn = mk(S([[-2.2, -3.5, 0, 2.6, NL], [2.2, -3.5, 0, 2.6, 0x66bfe8], [-3.2, 1.4, 0, 2, NX], [3.2, 1.4, 0, 2, NX]]), C([-2.2, -6, 0], [-2.2, -12, 0], .7, NL), C([2.2, -6, 0], [2.2, -12, 0], .7, NL), C([-3.2, 3, 0], [-2.5, 12, 0], .7, NX), C([3.2, 3, 0], [2.5, 12, 0], .7, NX));
G.ncad = mk(S(chain([[-1.5, -11, 0], [-1.2, -8, 0], [-.6, -5, 0], [0, -2, 0], [.8, 1, 0]], 1.4, 0xc5a3ff)), S(chain([[1.5, 11, 0], [1.2, 8, 0], [.6, 5, 0], [0, 2.4, .8], [-.8, -.6, 1]], 1.4, 0xe7b3ff)));
// organelle-membrane proteins: +Y = cytosol (outward from organelle)
G.vatpase = mk(TM(3.5, .7), C([0, 2.5, 0], [0, 8, 0], 1.3, .8), S(ring(6, 3.2, 2.6, 11, 0, 1, .78)), C([4.2, 0, 0], [4.6, 12, 0], .6, .6), C([-2.1, 0, 3.6], [-2.3, 12, 4], .6, .6), C([-2.1, 0, -3.6], [-2.3, 12, -4], .6, .6));
G.atp_synthase = mk(TM(3, .7), C([0, 2.5, 0], [0, 7, 0], 1.2, .8), S(ring(6, 3.1, 2.6, 10.5, 0, 1, .75)), S([[0, 13.6, 0, 2, .85], [4, 0, 0, 2, .6]], 0), C([4.6, -1, 0], [5.2, 13.5, 0], .7, .6, 4));
const CI = 0x5aa9e6, CIII = 0xf4a261, CIV = 0x8bd17c;
G.respirasome = mk(S([[-10, 0, 0, 2.8, CI], [-6, 0, 0, 2.8, CI], [-2, 0, 0, 2.8, CI], [2, 0, 0, 2.8, CI], [6, 0, 0, 2.9, CI], [6.5, 4.5, 0, 3, CI], [7.5, 9, 0, 3, CI], [8, 13.5, 0, 2.8, CI],
  [-3, 0, 6.5, 3.2, CIII], [2.5, 0, 6.5, 3.2, CIII], [-3, 5, 6.5, 2.6, CIII], [2.5, 5, 6.5, 2.6, CIII], [-.3, -4.5, 6.5, 2.2, CIII], [-9, 0, 6, 3, CIV], [-9, -3.5, 6, 1.9, CIV]]));
G.cytc = mk(S([[0, 0, 0, 1.6]]));
G.vdac = mk(C([0, -2.5, 0], [0, 2.5, 0], 1.9, 1, 8), C([0, -2.7, 0], [0, 2.7, 0], 1, .3, 6));
G.tom = mk(S([...ring(3, 2.4, 1.9, 0), [4, 3.5, 0, 1.6, .8], [-3.5, 3.5, 2, 1.6, .8], [0, 3.8, -4, 1.5, .8]]));
G.mtdna = mk(torus(9, .9, 0, 0xffd166, 28), S([[9, 0, 0, 2.2, 0x9ad1ff], [-6, 0, 6.5, 2.2, 0x9ad1ff], [-5, 0, -7.5, 2.2, 0x9ad1ff], [2, 0, 8.8, 2.2, 0x9ad1ff], [3, 0, -8.5, 2.2, 0x9ad1ff]]));
G.pdh = mk(S(fib(12).map(d => [d[0] * 9, d[1] * 9, d[2] * 9, 4.8])), S(fib(20).map(d => [d[0] * 16.5, d[1] * 16.5, d[2] * 16.5, 3.4, .72]), 0));
G.ip3r = mk(S([...ring(4, 4, 3.2, 0, 0, .8), ...ring(4, 6.5, 4.6, 8, Math.PI / 4), [0, 13, 0, 4.5, .9]]));
G.ryr = mk(S([...ring(4, 4.5, 3.5, 0, 0, .8), ...ring(4, 9, 6.5, 9, Math.PI / 4), ...ring(4, 6, 4.5, 16, 0, .9)]));
G.serca = mk(TM(3, .8), S([[0, 6, 0, 3.4], [2.5, 10, 0, 2.8, .85], [-2.5, 9.5, 0, 2.6, .9]]));
G.pdi = mk(S([[-3, 2, 0, 1.8], [-1.5, -1.5, 0, 1.8, .85], [1.5, -1.5, 0, 1.8], [3, 2, 0, 1.8, .85]]));
G.calreticulin = mk(S([[0, 0, 0, 2.3]]), S(chain([[2, 1, 0], [4, 2.5, 0], [6, 3, .8], [8, 2.5, 1.5]], .9, .8), 0));
G.lamp1 = mk(TM(.9), S([[0, -4.5, 0, 2.2], [.8, -8, 0, 2, .85], [-1.5, -6, 1, 1, .7], [1.8, -5, -1, 1, .7]]));
G.mtorc1 = mk(S([[-5, 4, 0, 4.5], [5, 4, 0, 4.5, .85], [-3, 9, 0, 3.2, .9], [3, 9, 0, 3.2, .8], [0, 6, 2, 2.5, .7]]));
// ---- synapse ----
G.snare = mk(C([-6, 0, .7], [6, .6, .7], .6, 0xff5d5d, 5), C([-6, .7, 0], [6, .7, -.6], .6, 0x6ee06e, 5), C([-6, -.7, 0], [6, -.7, .6], .6, 0x4fcf7f, 5), C([-6, 0, -.7], [6, -.6, -.7], .6, 0x5aa9ff, 5), S([[-4, -2.6, 0, 2.3, 0xffc078], [3, 2, 0, 1.2, 0xffffff]]));
G.bassoon = mk(S([[0, 2, 0, 5], [0, 8, 0, 4, .85], [0, 13, 0, 3, .8], [3, 5, 2, 2.5, .9], [-3, 4, -2, 2.5, .9]]), C([0, 13, 0], [4, 28, 2], .7, .7, 4), C([0, 13, 0], [-5, 26, -3], .7, .7, 4), C([0, 13, 0], [1, 30, -4], .7, .7, 4));
G.synapsin = mk(S([[-2, 0, 0, 2.2], [2, 0, 0, 2.2, .8]]), C([-2, 0, 0], [-7, 2, 0], .5, .7, 4), C([2, 0, 0], [7, -2, 0], .5, .7, 4));
G.dcv = mk(S([[0, 0, 0, 45, .9]], 2), S([[0, 0, 0, 30, .35]], 1), S(fib(8).map(d => [d[0] * 45, d[1] * 45, d[2] * 45, 3, .7]), 0));
G.svLo = mk(S([[0, 0, 0, 20, 0xe9e2c8]], 1));
G.sv = (() => {
  const d = fib(40), parts = [S([[0, 0, 0, 20, 0xe9e2c8]], 2)]; let i = 0;
  const at = (k, r) => d[k].map(x => x * r);
  parts.push(C(at(0, 19), at(0, 27), 1.3, 0xff8a5b), S([[...at(0, 30), 4.6, 0xff8a5b]]), S([[...at(0, 21), 3.2, 0xe0703f]], 0)); i = 1;      // V-ATPase
  for (let k = 0; k < 14; k++, i++) parts.push(C(at(i, 19.5), at(i, 26.5), .5, 0x4d9de0, 4));                                        // synaptobrevin/VAMP2
  for (let k = 0; k < 6; k++, i++) parts.push(S([[...at(i, 22), 1.7, 0xff5d8f], [...at(i, 25), 1.6, 0xff85a8]], 0));                  // synaptotagmin-1
  for (let k = 0; k < 8; k++, i++) parts.push(S([[...at(i, 20.5), 2, 0x9bc53d]], 0));                                                // synaptophysin
  for (let k = 0; k < 5; k++, i++) parts.push(S([[...at(i, 20.3), 2.2, 0xffd23f]], 0));                                              // VGLUT1
  for (let k = 0; k < 2; k++, i++) parts.push(S([[...at(i, 20.5), 2.3, 0xb388eb], [...at(i, 24), 2, 0xc9a6f5]], 0));                  // SV2
  for (let k = 0; k < 4; k++, i++) parts.push(S([[...at(i, 22), 1.4, 0xffffff]], 0));                                                // Rab3
  return mk(...parts);
})();
G.psd95 = mk(S(chain([[0, -1.5, 0], [.6, -4.5, 0], [0, -7.5, .5], [-.6, -10.5, 0], [0, -13.5, 0]], 1.5, 1, .82)));
G.gkap = mk(C([0, 0, 0], [2, -8, 1], .9), S([[0, 0, 0, 1.3], [2, -8, 1, 1.3, .8]]));
G.shank = mk(S([[0, 0, 0, 2.4], [1, -4, 0, 2, .85], [0, -8, 1, 2, .9], [-1, -12, 0, 2.2, .8], [0, -15.5, 0, 2.4, .7]]));
G.homer = mk(C([-22, 0, 0], [22, 0, 0], .8, .85), S([[-23, 0, 1.6, 1.8], [-23, 0, -1.6, 1.8], [23, 0, 1.6, 1.8], [23, 0, -1.6, 1.8]]));
G.syngap = mk(S([[0, 0, 0, 2.4], [2.5, -2.5, 0, 2, .85], [-2.5, -2.5, 0, 2, .9]]), C([0, -2, 0], [0, -12, 0], .8, .75));
// ---- more of the postsynaptic density (membrane proteins: +Y towards the cleft) ----
const arcPts = (n, R, a0, a1, y0 = 0, dy = 0) => Array.from({ length: n }, (_, i) => { const a = a0 + (a1 - a0) * i / (n - 1); return [R * Math.cos(a), y0 + dy * i, R * Math.sin(a)]; });
G.tarp = mk(S([...ring(4, 1.3, 1.25, 0), [0, 3.2, 0, 1.7, .85]]), C([0, -1, 0], [1.5, -7, 0], .5, .75, 4));
G.densin = mk(S(chain(arcPts(8, 4, 0, 4.4, -3), 1.25, 1, .82)), C([4, -3, 0], [4, 1.5, 0], .7, .7, 5));
G.akap79 = mk(S([...chain([[-6, 0, 0], [-3, .6, 0], [0, 0, 0], [3, -.6, 0], [6, 0, 0]], 1.2, 1, .85), [-6, -2.6, 0, 2, .7], [6, -2.8, 0, 2.3, .6]]));
G.irsp53 = mk(S(chain(arcPts(9, 14, 1.0, 2.14), 1.35, 1, .85)), S([[9, -3, 12, 1.6, .7], [-9, -3, 12, 1.6, .7]]));
G.kalirin = mk(S(chain(Array.from({ length: 11 }, (_, i) => [1.4 * Math.sin(i * 1.3), -i * 2.6, 1.4 * Math.cos(i * 1.3)]), 1.5, 1, .8)), S([[0, -30, 0, 2.6, .7]]));
G.cortactin = mk(S([[0, 0, 0, 2.2], ...chain(Array.from({ length: 6 }, (_, i) => [1.2 * Math.sin(i * 1.5), -3 - i * 2.2, 1.2 * Math.cos(i * 1.5)]), 1.1, .85, .7), [0, -18, 0, 1.5, .6]]));
G.drebrin = mk(S([[0, 0, 0, 2.3], [2.5, -1.5, 0, 1.8, .85]]), C([0, -1, 0], [-2, -13, 1], .7, .75, 5));
G.actinin = mk(C([0, -17, .8], [0, 17, .8], 1, .9, 6), C([0, -17, -.8], [0, 17, -.8], 1, .8, 6), S([[1.5, 19, 0, 2.2], [-1.5, 19, 0, 2, .85], [1.5, -19, 0, 2.2], [-1.5, -19, 0, 2, .85]]));
G.spinophilin = mk(S([[0, 0, 0, 2.1], [0, -4, 1, 1.9, .8]]), C([0, -5, 1], [0, -15, 0], .65, .7, 5), C([1.2, -5, 1], [1.2, -15, 0], .65, .85, 5));
G.neurogranin = mk(S([[0, 0, 0, 1.25], [1.4, -1.2, 0, .8, .8], [2.3, -2.6, .4, .7, .7]], 0));
G.arc_capsid = mk(S(fib(72).map(([x, y, z], i) => [x * 14, y * 14, z * 14, 2.3, i % 6 ? 1 : .7]), 0));
G.pick1 = mk(S(chain(arcPts(7, 7, .9, 2.24), 1.4, 1, .85)), S([[5.5, -3, 6.5, 1.6, .7], [-5.5, -3, 6.5, 1.6, .7]]));
G.lrrtm = mk(S(chain(arcPts(8, 3.2, .3, 4.6, 4.5), 1.2, 1, .82)), C([3, 4.5, 1], [0, -2, 0], .7, .75, 5), S([[0, -4, 0, 1.2, .7]], 0));
G.ephb = mk(S([[0, 17, 0, 2.3], [.8, 13, 0, 1.9, .9], [0, 9.5, .6, 1.6, .85], [-.5, 6.5, 0, 1.6, .8], [0, -5.5, 0, 2.4, .7], [1.8, -8, 0, 1.6, .6]]), C([0, 5, 0], [0, -3.5, 0], .6, .75, 5));
G.tmsb4 = mk(S([[0, 0, 0, .9], [1.1, .5, 0, .8, .85], [2.1, .2, .5, .75, .75]], 0));
G.crmp2 = mk(S([[2.6, 2.6, 0, 2.8], [-2.6, 2.6, 0, 2.8, .85], [2.6, -2.6, 0, 2.8, .9], [-2.6, -2.6, 0, 2.8, .8]]));
G.stathmin = mk(C([0, -9, 0], [0, 9, 0], .7, .9, 5), S([[0, 10, 0, 1.2, .8]], 0));
G.mdh = mk(S([[-2.2, 0, 0, 2.6], [2.2, 0, 0, 2.6, .85]]));
G.pgam = mk(S([[-1.9, 0, 0, 2.2], [1.9, 0, 0, 2.2, .85]]));
G.prdx = mk(S(ring(10, 5.2, 1.9, 0, 0, 1, .8)));
G.eef2 = mk(S([[0, 0, 0, 2.6], [2.5, 2.5, 0, 2.1, .85], [-2, 3, 1, 1.9, .9], [.5, -3.5, 0, 2, .8], [1, -6.5, .5, 1.6, .7]]));
G.arf1 = mk(S([[0, 0, 0, 1.75], [1.2, -1.5, 0, .9, .75]]));
G.pebp1 = mk(S([[0, 0, 0, 1.75], [1.3, 1, .5, 1.1, .85]]));
G.calbindin = mk(S([[0, 0, 0, 1.9], [2.2, .8, 0, 1.6, .85], [-1.8, 1.4, .8, 1.5, .9]]));
G.pvalb = mk(S([[0, 0, 0, 1.5], [1.5, .6, .4, 1.2, .85]]));
G.darpp32 = mk(S([[0, 0, 0, 1.5], [1.6, -1.2, 0, 1.1, .85], [2.6, -2.8, .5, 1, .75], [3.2, -4.6, 0, .9, .7]], 0));
G.chat = mk(S([[0, 0, 0, 2.5], [2.6, 1.4, 0, 2.2, .85]]));
G.gephyrin = mk(S([...ring(3, 2.2, 2, 0), ...ring(3, 6.5, 2.2, 0, Math.PI / 3, .8)]), ...[0, 1, 2].map(k => { const a = Math.PI / 3 + k / 3 * TAU; return C([0, 0, 0], [6.5 * Math.cos(a), 0, 6.5 * Math.sin(a)], .7, .7, 4); }));
// ---- motors (track along +Z, MT surface normal +Y, origin on the MT surface) ----
const kinHead = [S([[0, 2.3, 0, 2.5], [0, 2.4, 2.8, 1.9, .85]])];
const kinBody = [C([0, 3, -4], [0, 7.5, 0], .55, .9), C([0, 3, 4], [0, 7.5, 0], .55, .9), C([0, 7.5, 0], [0, 35, -6], .75, .8), S([[0, 35, -6, 1.3, .9]], 0), C([0, 35, -6], [0, 66, -12], .75, .8), S([[-2.5, 67, -12, 2.3, .65], [2.5, 67, -12, 2.3, .65], [0, 70.5, -12, 1.7, .6]])];
G.kin_head = mk(...kinHead); G.kin_body = mk(...kinBody);
G.kinesin = mk(...kinBody, S([[0, 2.3, -4, 2.5], [0, 2.4, -1.2, 1.9, .85], [0, 2.3, 4, 2.5], [0, 2.4, 6.8, 1.9, .85]]));
const dynLeg = (x) => [S([[x, 1.2, 0, 1.4, .8]]), C([x, 1.2, 0], [x, 13.5, -3], .55, .85), S(Array.from({ length: 6 }, (_, i) => { const a = i / 6 * TAU; return [x, 18 + 4.4 * Math.cos(a), -4 + 4.4 * Math.sin(a), 2.4, i % 2 ? .85 : 1]; })), S([[x, 18, -4, 1.6, .7]], 0)];
const dynBody = [C([-6, 19, -4], [0, 33, -8], .8, .8), C([6, 19, -4], [0, 33, -8], .8, .8), C([0, 37, -30], [0, 37, 12], 2.7, 0xffb3c7, 8), S([[0, 41, -27, 3.6, 0xff8fab], [0, 37, 12, 2.9, 0xff8fab]]), C([0, 39, 10], [0, 12, 24], .6, 0xff8fab, 4), S([[0, 11, 24, 1.5, 0xff8fab]], 0), C([0, 34, -20], [0, 50, -10], .7, 0xfff3b0, 4)];
G.dyn_leg = mk(...dynLeg(0)); G.dyn_body = mk(...dynBody);
G.dynein = mk(...dynBody, ...dynLeg(-6), ...dynLeg(6));
// red blood cell: biconcave disc (world units; axis = Y), scaled like the rest of the cell
{ const pr = []; for (let i = 0; i <= 28; i++) { const x = i / 28, th = x * Math.PI; const r = 3.9 * Math.sin(th) ** .8, y = Math.cos(th) * (.38 + 1.0 * Math.sin(th) ** 2.2) * 1.05; pr.push(new THREE.Vector2(Math.max(r, .0001), y)); }
  G.rbc = prep(new THREE.LatheGeometry(pr, 36), 0xffffff); G.rbc.computeVertexNormals(); }
for (const k in G) if (!G[k].boundingSphere) G[k].computeBoundingSphere();

// ---------------------------------------------------------------- real structures
// assets/proteins.bin holds molecular surfaces computed from PDB / OPM coordinates (tools/build_proteins.py).
// Each replaces the procedural placeholder of the same key, re-oriented to match the placeholder's frame.
export const STRUCT = {};
function eig3(m) { // Jacobi eigen-decomposition of a symmetric 3x3 (row-major array of 9)
  const a = [[m[0], m[1], m[2]], [m[1], m[4], m[5]], [m[2], m[5], m[8]]], v = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  for (let it = 0; it < 24; it++) for (const [p, q] of [[0, 1], [0, 2], [1, 2]]) {
    if (Math.abs(a[p][q]) < 1e-14) continue;
    const th = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
    for (let k = 0; k < 3; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
    for (let k = 0; k < 3; k++) { const x = a[p][k], y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
    for (let k = 0; k < 3; k++) { const x = v[k][p], y = v[k][q]; v[k][p] = c * x - s * y; v[k][q] = s * x + c * y; }
  }
  return [0, 1, 2].map(i => ({ w: a[i][i], v: V3(v[0][i], v[1][i], v[2][i]) })).sort((x, y) => y.w - x.w);
}
function frame(g) {
  const p = g.attributes.position, n = p.count, c = V3(), m = new Array(9).fill(0), d = V3();
  for (let i = 0; i < n; i++) c.add(d.fromBufferAttribute(p, i)); c.multiplyScalar(1 / n);
  for (let i = 0; i < n; i++) { d.fromBufferAttribute(p, i).sub(c); m[0] += d.x * d.x; m[1] += d.x * d.y; m[2] += d.x * d.z; m[4] += d.y * d.y; m[5] += d.y * d.z; m[8] += d.z * d.z; }
  const e = eig3(m.map(x => x / n)); g.computeBoundingBox();
  return { c, e, box: g.boundingBox };
}
function decode(buf, base, m) {
  const nv = m.nv, q = new Uint16Array(buf, base + m.off, nv * 3), nb = new Int8Array(buf, base + m.off + nv * 6, nv * 3), cb = new Uint8Array(buf, base + m.off + nv * 9, nv * 3);
  const ib = new Uint16Array(buf.slice(base + m.off + nv * 12, base + m.off + nv * 12 + m.nt * 6));
  const pos = new Float32Array(nv * 3), nor = new Float32Array(nv * 3), col = new Float32Array(nv * 3);
  for (let i = 0; i < nv * 3; i++) { const k = i % 3; pos[i] = (m.min[k] + q[i] / 65535 * (m.max[k] - m.min[k])) * NM; nor[i] = nb[i] / 127; col[i] = cb[i] / 255; }
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setAttribute('normal', new THREE.BufferAttribute(nor, 3)); g.setAttribute('color', new THREE.BufferAttribute(col, 3));
  g.setIndex(new THREE.BufferAttribute(ib, 1));
  return g;
}
export async function loadStructures(url = './assets/proteins.bin') {
  const buf = await (await fetch(url)).arrayBuffer(), hl = new DataView(buf).getUint32(0, true);
  const head = JSON.parse(new TextDecoder().decode(new Uint8Array(buf, 4, hl))), base = 4 + hl;
  for (const key in head) {
    const h = head[key], hi = decode(buf, base, h.hi), lo = decode(buf, base, h.lo), old = G[key], M = new THREE.Matrix4();
    if (old) {
      const fo = frame(old);
      if (h.mem) { // OPM frame: flip only if the placeholder's bulk sits on the other side of the bilayer
        const fn = frame(hi), ext = fo.box.max.y - fo.box.min.y;
        if (Math.abs(fo.c.y) > 0.08 * ext && Math.sign(fo.c.y) !== Math.sign(fn.c.y)) M.makeRotationX(Math.PI);
      } else {
        const [a, b] = fo.e, x = a.v.clone().normalize(), y = b.v.clone().addScaledVector(x, -b.v.dot(x)).normalize(), z = x.clone().cross(y);
        M.makeBasis(x, y, z).setPosition(fo.c);
      }
    }
    for (const g of [hi, lo]) { g.applyMatrix4(M); g.computeBoundingSphere(); g.computeBoundingBox(); }
    hi.userData.lo = lo; G[key] = hi; STRUCT[key] = { pdb: h.pdb, atoms: h.atoms, chains: h.chains, src: h.src };
  }
  // whole kinesin = procedural stalk + two real motor domains
  const withHeads = (head) => { const a = head.clone(), b = head.clone(); a.translate(0, 0, -4 * NM); b.translate(0, 0, 4 * NM); const g = merge([G.kin_body.clone(), a, b]); g.computeBoundingSphere(); return g; };
  const kl = withHeads(G.kin_head.userData.lo); G.kinesin = withHeads(G.kin_head); G.kinesin.userData.lo = kl;
}
