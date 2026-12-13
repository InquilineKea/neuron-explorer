// Compartmental cable model with Hodgkin–Huxley membranes (after Hodgkin & Huxley 1952; Rall 1959; see C. Koch,
// "Biophysics of Computation", ch. 2, 6, 19).  One lumped "equivalent" dendrite — soma — axon (initial segment,
// then either nodes + myelinated internodes or a uniform unmyelinated fibre).
//   a_i C_i dV_i/dt = -a_i (I_Na + I_K + I_L - I_syn - I_inj) + Σ_j g_ij (V_j - V_i)
// Units: mV, ms, µA/cm², mS/cm², µF/cm².  Kinetics are the squid-axon ones sped up by a Q10 factor.
// The geometry of the 3D model is compressed, so the axial couplings are chosen to give sensible space constants
// in model units rather than derived from real diameters: voltages, currents and timing are a simulation,
// distances are not to scale.
export const ENa = 50, EK = -77, EL = -54.4, VREST = -65;
const am = (v) => { const x = v + 40; return Math.abs(x) < 1e-6 ? 1 : .1 * x / (1 - Math.exp(-x / 10)); }, bm = (v) => 4 * Math.exp(-(v + 65) / 18);
const ah = (v) => .07 * Math.exp(-(v + 65) / 20), bh = (v) => 1 / (1 + Math.exp(-(v + 35) / 10));
const an = (v) => { const x = v + 55; return Math.abs(x) < 1e-6 ? .1 : .01 * x / (1 - Math.exp(-x / 10)); }, bn = (v) => .125 * Math.exp(-(v + 65) / 80);

export class Cable {
  // o: { nd, na, dendLen, axonLen, ais:[s0,s1], internodes:[[s0,s1]...], pace }
  constructor(o) {
    const nd = this.nd = o.nd || 40, na = this.na = o.na || 100, N = this.N = nd + 1 + na; this.o = o; this.iS = nd; this.phi = 3;
    const f = (v) => new Float64Array(N).fill(v);
    this.V = f(VREST); this.m = f(.053); this.h = f(.596); this.n = f(.318);
    this.gNa = f(0); this.gK = f(0); this.gL = f(.3); this.C = f(1); this.area = f(1); this.gc = f(0); // gc[i] couples i and i+1
    this.INa = f(0); this.IK = f(0); this.IL = f(0); this.Iax = f(0); this.Isyn = f(0); this.type = new Array(N).fill('dend');
    this.dxD = o.dendLen / nd; this.dxA = o.axonLen / na; this.t = 0; this.gsyn = 0; this.synT = -1e9; this.inj = 0; this.injT = 0; this.bias = o.pace || 0;
    this.synI = Math.round(nd * (1 - .55)); // synapses 55% of the way out along the equivalent dendrite
    // dendrite: index 0 = tip, nd-1 = next to soma.  Weakly excitable so spikes back-propagate with decrement.
    for (let i = 0; i < nd; i++) { this.gNa[i] = 9; this.gK[i] = 5; this.area[i] = 2.2; this.gc[i] = 90; }
    this.type[nd] = 'soma'; this.gNa[nd] = 110; this.gK[nd] = 22; this.area[nd] = 5; this.gc[nd] = 40; this.gc[nd - 1] = 60;
    for (let k = 0; k < na; k++) {
      const i = nd + 1 + k, s = (k + .5) * this.dxA; let ty = 'axon';
      if (s >= o.ais[0] * .6 && s <= o.ais[1]) ty = 'ais'; else if ((o.internodes || []).some(n => s > n[0] && s < n[1])) ty = 'myelin'; else if ((o.internodes || []).length && s > o.ais[1] && s < o.internodes[o.internodes.length - 1][1] + 1) ty = 'node';
      this.type[i] = ty; this.gc[i] = 30;
      if (ty === 'ais') { this.gNa[i] = 320; this.gK[i] = 70; }
      else if (ty === 'node') { this.gNa[i] = 700; this.gK[i] = 100; this.gL[i] = 2; }
      else if (ty === 'myelin') { this.gNa[i] = 0; this.gK[i] = 0; this.gL[i] = .004; this.C[i] = .04; this.gc[i] = 30; }
      else { this.gNa[i] = 120; this.gK[i] = 36; }
    }
    // let gates settle
    // per-compartment leak reversal chosen so that every compartment rests at exactly VREST, whatever its channel mix
    this.EL = f(EL);
    for (let i = 0; i < N; i++) { this.settle(i); const v = VREST, ina = this.gNa[i] * this.m[i] ** 3 * this.h[i] * (v - ENa), ik = this.gK[i] * this.n[i] ** 4 * (v - EK); this.EL[i] = v + (ina + ik) / this.gL[i]; }
    this.dt = .0005;
  }
  settle(i) { const v = this.V[i]; this.m[i] = am(v) / (am(v) + bm(v)); this.h[i] = ah(v) / (ah(v) + bh(v)); this.n[i] = an(v) / (an(v) + bn(v)); }
  // synaptic volley on the dendrite (AMPA-like alpha conductance, E_rev = 0 mV)
  synapse(g = 60) { this.synT = this.t; this.gpk = g; }
  pulse(i = 160, dur = 1) { this.inj = i; this.injT = this.t + dur; }
  step(ms) {
    const { V, m, h, n, gNa, gK, gL, C, area, gc, INa, IK, IL, Iax, Isyn, N, phi } = this, dt = this.dt, steps = Math.max(1, Math.round(ms / dt));
    for (let k = 0; k < steps; k++) {
      const ts = this.t - this.synT, tau = .8, gs = ts >= 0 && ts < 8 ? this.gpk * (ts / tau) * Math.exp(1 - ts / tau) : 0, ij = this.t < this.injT ? this.inj : 0;
      for (let i = 0; i < N - 1; i++) Iax[i] = gc[i] * (V[i] - V[i + 1]); // current flowing from i to i+1
      for (let i = 0; i < N; i++) {
        const v = V[i]; let ion = gL[i] * (v - this.EL[i]); IL[i] = ion;
        if (gNa[i] > 0) {
          const a1 = am(v), b1 = bm(v), a2 = ah(v), b2 = bh(v), a3 = an(v), b3 = bn(v);
          m[i] += dt * phi * (a1 * (1 - m[i]) - b1 * m[i]); h[i] += dt * phi * (a2 * (1 - h[i]) - b2 * h[i]); n[i] += dt * phi * (a3 * (1 - n[i]) - b3 * n[i]);
          INa[i] = gNa[i] * m[i] * m[i] * m[i] * h[i] * (v - ENa); const n2 = n[i] * n[i]; IK[i] = gK[i] * n2 * n2 * (v - EK); ion += INa[i] + IK[i];
        }
        let ext = 0; if (i >= this.synI - 4 && i <= this.synI + 4) { Isyn[i] = -gs * v; ext += Isyn[i]; } else Isyn[i] = 0;
        if (i === this.iS) ext += ij + this.bias;
        const ax = (i > 0 ? Iax[i - 1] : 0) - (i < N - 1 ? Iax[i] : 0);
        this._d[i] = (-(ion - ext) + ax / area[i]) / C[i];
      }
      for (let i = 0; i < N; i++) V[i] += dt * this._d[i];
      this.t += dt;
    }
  }
  get _d() { return this.__d || (this.__d = new Float64Array(this.N)); }
  // index of the compartment at arc length s on the axon / at distance s from the soma along a dendrite
  axonI(s) { return this.nd + 1 + Math.max(0, Math.min(this.na - 1, Math.floor(s / this.dxA))); }
  dendI(s) { return Math.max(0, Math.min(this.nd - 1, this.nd - 1 - Math.floor(s / this.dxD))); }
}
