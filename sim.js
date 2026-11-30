// Rb-87 cooling physics: MOT (Doppler cooling, rate equations + photon shot noise)
// and evaporative cooling in a magnetic trap (DSMC elastic collisions + RF knife).
// DOM-free so it can run in node (check.js) and in the browser (index.html).
(function (root) {
  'use strict';
  const C = {
    hbar: 1.054571817e-34, h: 6.62607015e-34, kB: 1.380649e-23, muB: 9.2740100783e-24,
    m: 1.443160648e-25,            // Rb-87 mass (kg)
    lambda: 780.241e-9,            // D2 line
    Gamma: 2 * Math.PI * 6.0666e6, // natural linewidth (rad/s)
    a: 98.98 * 5.29177e-11,        // s-wave scattering length
  };
  C.k = 2 * Math.PI / C.lambda;
  C.vrec = C.hbar * C.k / C.m;                         // 5.9 mm/s recoil velocity
  C.sigma = 8 * Math.PI * C.a * C.a;                   // identical-boson cross section
  C.TD = C.hbar * C.Gamma / (2 * C.kB);                // Doppler limit, 146 µK
  C.Trec = (C.hbar * C.k) ** 2 / (C.m * C.kB);         // recoil temperature, 362 nK
  C.omega = 2 * Math.PI * 150;                         // magnetic trap frequency (isotropic)
  C.nu0 = 1e6;                                         // RF resonance at trap bottom (Hz)
  C.wBeam = 5e-3;                                      // beam 1/e² radius (m)

  const NSIM = 2000, CAP = 2 * NSIM;
  const W0 = 5e4;                  // real atoms per simulated atom -> 1e8 atoms when full
  const R_SPAWN = 7e-3, R_LOST = 15e-3, V_MAX = 30;
  const TAU_BG = 30;               // background-gas lifetime (s)
  const GRID = 12;                 // DSMC cells per axis (cover ±3σ)
  const DUR = { mot: 0.02, cool: 0.015, trap: 0.1 };

  let spare = null;
  function gauss() {
    if (spare !== null) { const s = spare; spare = null; return s; }
    let u, v, r;
    do { u = 2 * Math.random() - 1; v = 2 * Math.random() - 1; r = u * u + v * v; } while (r >= 1 || r === 0);
    const f = Math.sqrt(-2 * Math.log(r) / r);
    spare = v * f; return u * f;
  }
  function dir(out) {
    const c = 2 * Math.random() - 1, s = Math.sqrt(1 - c * c), p = 2 * Math.PI * Math.random();
    out[0] = s * Math.cos(p); out[1] = s * Math.sin(p); out[2] = c; return out;
  }
  const now = () => (typeof performance !== 'undefined' ? performance.now() : Date.now());

  function Sim() { this.reset(); }
  const P = Sim.prototype;

  P.reset = function () {
    this.x = new Float64Array(CAP); this.y = new Float64Array(CAP); this.z = new Float64Array(CAP);
    this.vx = new Float64Array(CAP); this.vy = new Float64Array(CAP); this.vz = new Float64Array(CAP);
    this.n = NSIM; this.W = W0; this.t = 0; this.stage = 'mot'; this.stageT = 0;
    this.p = { det: -2, s: 1, grad: 10, rfEnd: 1.08e6, evapTime: 6 };
    this.ramp = null; this.U = Infinity; this.U0 = Infinity; this.done = false;
    this.coll = 0; this.collT = 0; this.gamma = 0; this.lost = 0;
    this.hist = []; this.nextRec = 0;
    this.cellCount = new Int32Array(GRID ** 3 + 1); this.cellOf = new Int32Array(CAP); this.order = new Int32Array(CAP);
    for (let i = 0; i < this.n; i++) this.spawn(i);
  };

  // A vapour atom from the slow tail of the 300 K Maxwell-Boltzmann distribution (f ∝ v² for v ≪ 240 m/s).
  const d3 = [0, 0, 0];
  P.spawn = function (i) {
    const r = R_SPAWN * Math.cbrt(Math.random()); dir(d3);
    this.x[i] = r * d3[0]; this.y[i] = r * d3[1]; this.z[i] = r * d3[2];
    const v = V_MAX * Math.cbrt(Math.random()); dir(d3);
    this.vx[i] = v * d3[0]; this.vy[i] = v * d3[1]; this.vz[i] = v * d3[2];
  };

  P.remove = function (i) {
    const j = --this.n;
    this.x[i] = this.x[j]; this.y[i] = this.y[j]; this.z[i] = this.z[j];
    this.vx[i] = this.vx[j]; this.vy[i] = this.vy[j]; this.vz[i] = this.vz[j];
    this.lost++;
  };

  // ---- MOT: six beams, quadrupole field (coil axis z, radial gradient half the axial one)
  P.stepMOT = function (dt) {
    const G = C.Gamma, D = this.p.det * G, k = C.k, s0 = this.p.s, w2 = C.wBeam ** 2, vr = C.vrec;
    const beta = C.muB * this.p.grad * 0.01 / C.hbar; // Zeeman shift per metre (rad/s/m), µ' = µB for the cycling transition
    const iG2 = 4 / (G * G), respawn = this.stage === 'mot';
    const { x, y, z, vx, vy, vz } = this;
    for (let i = this.n - 1; i >= 0; i--) {
      const X = x[i], Y = y[i], Z = z[i];
      const sx = s0 * Math.exp(-2 * (Y * Y + Z * Z) / w2), sy = s0 * Math.exp(-2 * (X * X + Z * Z) / w2), sz = s0 * Math.exp(-2 * (X * X + Y * Y) / w2);
      // shift seen by the +axis beam is D - (kv + βx); the -axis beam sees D + (kv + βx)
      const hx = k * vx[i] + 0.5 * beta * X, hy = k * vy[i] + 0.5 * beta * Y, hz = k * vz[i] + beta * Z;
      const xp = 0.5 * G * sx / (1 + sx + iG2 * (D - hx) ** 2), xm = 0.5 * G * sx / (1 + sx + iG2 * (D + hx) ** 2);
      const yp = 0.5 * G * sy / (1 + sy + iG2 * (D - hy) ** 2), ym = 0.5 * G * sy / (1 + sy + iG2 * (D + hy) ** 2);
      const zp = 0.5 * G * sz / (1 + sz + iG2 * (D - hz) ** 2), zm = 0.5 * G * sz / (1 + sz + iG2 * (D + hz) ** 2);
      const ax = xp + xm, ay = yp + ym, az = zp + zm, emit = (ax + ay + az) / 3;
      // mean radiation pressure + shot noise of absorption (along the beam) and isotropic spontaneous emission
      vx[i] += vr * ((xp - xm) * dt + Math.sqrt((ax + emit) * dt) * gauss());
      vy[i] += vr * ((yp - ym) * dt + Math.sqrt((ay + emit) * dt) * gauss());
      vz[i] += vr * ((zp - zm) * dt + Math.sqrt((az + emit) * dt) * gauss());
      x[i] += vx[i] * dt; y[i] += vy[i] * dt; z[i] += vz[i] * dt;
      if (x[i] ** 2 + y[i] ** 2 + z[i] ** 2 > R_LOST * R_LOST) { if (respawn) this.spawn(i); else this.remove(i); }
    }
  };

  // ---- Magnetic trap: exact harmonic motion, background loss, RF knife, collisions
  P.stepTrap = function (dt) {
    const w = C.omega, c = Math.cos(w * dt), s = Math.sin(w * dt), half = 0.5 * C.m * w * w;
    const pLoss = dt / TAU_BG, rCut2 = this.U / half;
    const { x, y, z, vx, vy, vz } = this;
    for (let i = this.n - 1; i >= 0; i--) {
      let X = x[i], V = vx[i]; x[i] = X * c + V / w * s; vx[i] = V * c - X * w * s;
      X = y[i]; V = vy[i]; y[i] = X * c + V / w * s; vy[i] = V * c - X * w * s;
      X = z[i]; V = vz[i]; z[i] = X * c + V / w * s; vz[i] = V * c - X * w * s;
      if (x[i] ** 2 + y[i] ** 2 + z[i] ** 2 > rCut2 || Math.random() < pLoss) this.remove(i);
    }
    this.collide(dt);
    if (this.n > 1 && this.n < NSIM / 2) this.cloneAll();
  };

  // Keep statistics as atoms are evaporated: mirror every atom through the trap centre
  // (r,v) -> (-r,-v), which preserves the distribution, and halve the weight.
  P.cloneAll = function () {
    const n = this.n;
    for (let i = 0; i < n; i++) {
      const j = n + i;
      this.x[j] = -this.x[i]; this.y[j] = -this.y[i]; this.z[j] = -this.z[i];
      this.vx[j] = -this.vx[i]; this.vy[j] = -this.vy[i]; this.vz[j] = -this.vz[i];
    }
    this.n = 2 * n; this.W /= 2;
  };

  // Direct-simulation Monte Carlo (Bird's no-time-counter scheme) on a grid around the cloud.
  P.collide = function (dt) {
    const n = this.n; if (n < 2) return;
    const { x, y, z, vx, vy, vz, cellCount, cellOf, order } = this;
    let sx = 0, sy = 0, sz = 0, s2 = 0, v2 = 0;
    for (let i = 0; i < n; i++) { sx += x[i]; sy += y[i]; sz += z[i]; s2 += x[i] ** 2 + y[i] ** 2 + z[i] ** 2; v2 += vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2; }
    sx /= n; sy /= n; sz /= n;
    const sig = Math.sqrt(Math.max(s2 / n - sx * sx - sy * sy - sz * sz, 1e-30) / 3);
    const L = 6 * sig / GRID, V = L ** 3, gmax = 7 * Math.sqrt(v2 / (3 * n));
    cellCount.fill(0);
    for (let i = 0; i < n; i++) {
      const a = Math.floor((x[i] - sx) / L + GRID / 2), b = Math.floor((y[i] - sy) / L + GRID / 2), c = Math.floor((z[i] - sz) / L + GRID / 2);
      cellOf[i] = (a < 0 || b < 0 || c < 0 || a >= GRID || b >= GRID || c >= GRID) ? -1 : (a * GRID + b) * GRID + c;
      if (cellOf[i] >= 0) cellCount[cellOf[i] + 1]++;
    }
    for (let q = 1; q <= GRID ** 3; q++) cellCount[q] += cellCount[q - 1];
    const fill = cellCount.slice();
    for (let i = 0; i < n; i++) if (cellOf[i] >= 0) order[fill[cellOf[i]]++] = i;
    const pre = 0.5 * this.W * C.sigma * gmax * dt / V;
    let hits = 0;
    for (let q = 0; q < GRID ** 3; q++) {
      const start = cellCount[q], nc = cellCount[q + 1] - start; if (nc < 2) continue;
      const Mf = pre * nc * (nc - 1); let M = Math.floor(Mf) + (Math.random() < Mf % 1 ? 1 : 0);
      while (M--) {
        const i = order[start + Math.floor(Math.random() * nc)]; let j = order[start + Math.floor(Math.random() * (nc - 1))];
        if (j === i) j = order[start + nc - 1];
        const gx = vx[i] - vx[j], gy = vy[i] - vy[j], gz = vz[i] - vz[j], g = Math.sqrt(gx * gx + gy * gy + gz * gz);
        if (Math.random() * gmax >= g) continue;
        dir(d3); // isotropic s-wave scattering in the centre-of-mass frame
        const cx = 0.5 * (vx[i] + vx[j]), cy = 0.5 * (vy[i] + vy[j]), cz = 0.5 * (vz[i] + vz[j]), hg = 0.5 * g;
        vx[i] = cx + hg * d3[0]; vy[i] = cy + hg * d3[1]; vz[i] = cz + hg * d3[2];
        vx[j] = cx - hg * d3[0]; vy[j] = cy - hg * d3[1]; vz[j] = cz - hg * d3[2];
        hits++;
      }
    }
    this.coll += 2 * hits / n; this.collT += dt;
    if (this.collT > 0.02) { this.gamma = this.coll / this.collT; this.coll = 0; this.collT = 0; }
  };

  P.setStage = function (st) {
    this.stage = st; this.stageT = 0;
    if (st === 'mot') { this.p.det = -2; this.p.s = 1; }
    if (st === 'cool') this.ramp = { d0: this.p.det, s0: this.p.s, d1: -0.5, s1: 0.1, T: 5e-3 };
    if (st === 'trap') { // only the atoms sitting in the MOT are loaded into the magnetic trap
      for (let i = this.n - 1; i >= 0; i--) if (this.x[i] ** 2 + this.y[i] ** 2 + this.z[i] ** 2 > 4e-6 || this.vx[i] ** 2 + this.vy[i] ** 2 + this.vz[i] ** 2 > 4) this.remove(i);
      this.lost = 0; this.U = 10 * C.kB * this.stats().T;
    }
    if (st === 'evap') { this.U0 = this.U; }
  };

  P.rf = function () { return C.nu0 + this.U / (2 * C.h); };           // |2,2>: U = 2h(ν_RF − ν0)
  P.Uend = function () { return 2 * C.h * (this.p.rfEnd - C.nu0); };

  P.step = function (dt) {
    if (this.stage === 'cool' && this.ramp) {
      const f = Math.min(1, this.stageT / this.ramp.T), r = this.ramp;
      this.p.det = r.d0 + (r.d1 - r.d0) * f; this.p.s = r.s0 + (r.s1 - r.s0) * f;
      if (f === 1) this.ramp = null;
    }
    if (this.stage === 'evap') {
      const f = Math.min(1, this.stageT / this.p.evapTime), Ue = Math.min(this.Uend(), this.U0);
      this.U = this.U0 * Math.pow(Ue / this.U0, f); // exponential RF ramp
      if (f === 1) this.done = true;
    }
    if (this.stage === 'mot' || this.stage === 'cool') this.stepMOT(dt); else this.stepTrap(dt);
    this.t += dt; this.stageT += dt;
  };

  P.dt = function () {
    return (this.stage === 'mot' || this.stage === 'cool') ? 2e-6 : Math.min(1e-4, 0.1 / Math.max(this.gamma, 1));
  };

  // Advance by tPhys seconds of physical time, or until the compute budget (ms) is spent.
  P.advance = function (tPhys, budgetMs, auto) {
    const t0 = now(), end = this.t + tPhys;
    while (this.t < end) {
      this.step(this.dt());
      if (auto) {
        const d = DUR[this.stage];
        if (d && this.stageT >= d) this.setStage({ mot: 'cool', cool: 'trap', trap: 'evap' }[this.stage]);
        if (this.stage === 'evap' && this.stageT > this.p.evapTime + 0.3) return true;
      }
      if (this.t >= this.nextRec) this.record();
      if (now() - t0 > budgetMs) break;
    }
    return false;
  };

  P.record = function () {
    const s = this.stats();
    this.hist.push({ t: this.t, stage: this.stage, T: s.T, N: s.N, psd: s.psd });
    this.nextRec = this.t + (this.stage === 'mot' || this.stage === 'cool' ? 2.5e-4 : 0.02);
    if (this.hist.length > 3000) this.hist.splice(0, 1);
  };

  // Temperature, atom number, density and phase-space density of the trapped cloud.
  P.stats = function () {
    const inMOT = this.stage === 'mot' || this.stage === 'cool';
    let c = 0, mx = 0, my = 0, mz = 0, mvx = 0, mvy = 0, mvz = 0;
    const { x, y, z, vx, vy, vz } = this, idx = [];
    for (let i = 0; i < this.n; i++) {
      if (inMOT && (x[i] ** 2 + y[i] ** 2 + z[i] ** 2 > 4e-6 || vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2 > 4)) continue;
      idx.push(i); mx += x[i]; my += y[i]; mz += z[i]; mvx += vx[i]; mvy += vy[i]; mvz += vz[i]; c++;
    }
    const out = { N: c * this.W, T: NaN, psd: 0, n0: 0, sig: [0, 0, 0], Tc: 0, frac: 0 };
    if (c < 5) return out;
    mx /= c; my /= c; mz /= c; mvx /= c; mvy /= c; mvz /= c;
    let sx = 0, sy = 0, sz = 0, v2 = 0;
    for (const i of idx) { sx += (x[i] - mx) ** 2; sy += (y[i] - my) ** 2; sz += (z[i] - mz) ** 2; v2 += (vx[i] - mvx) ** 2 + (vy[i] - mvy) ** 2 + (vz[i] - mvz) ** 2; }
    out.T = C.m * v2 / c / (3 * C.kB);
    out.sig = [Math.sqrt(sx / c), Math.sqrt(sy / c), Math.sqrt(sz / c)];
    out.n0 = out.N / ((2 * Math.PI) ** 1.5 * out.sig[0] * out.sig[1] * out.sig[2]);
    const lam = C.h / Math.sqrt(2 * Math.PI * C.m * C.kB * out.T);
    out.psd = out.n0 * lam ** 3;
    if (!inMOT) {
      out.Tc = 0.94 * C.hbar * C.omega * Math.cbrt(out.N) / C.kB; // ideal Bose gas in a harmonic trap
      out.frac = out.T < out.Tc ? 1 - (out.T / out.Tc) ** 3 : 0;
      const aho = Math.sqrt(C.hbar / (C.m * C.omega)), N0 = out.frac * out.N;
      out.Rtf = N0 > 0 ? aho * Math.pow(15 * N0 * C.a / aho, 0.2) : 0; // Thomas-Fermi radius
    }
    return out;
  };

  // Doppler theory for the current settings: k_B T = ħΓ/4 · (1 + s + (2Δ/Γ)²) / (2|Δ|/Γ)
  Sim.TDoppler = (det, s) => C.hbar * C.Gamma / (4 * C.kB) * (1 + s + 4 * det * det) / (2 * Math.abs(det));
  Sim.C = C; Sim.NSIM = NSIM; Sim.CAP = CAP; Sim.DUR = DUR;
  root.Sim = Sim;
})(typeof globalThis !== 'undefined' ? globalThis : this);
