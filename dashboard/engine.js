/* SU(2) lattice gauge theory in 4 dimensions, small enough to read and fast enough to run live.
 *
 * The same file runs in the dashboard (as a Web Worker) and under Node (tests, long runs).
 * Conventions follow the manuscript, section "Numerical record":
 *   action  S = beta * sum_p (1 - 1/2 Tr U_p), links stored as unit quaternions
 *   twist   plaquettes of the (0,1) plane at x0 = x1 = 0 carry coupling beta (1 - 2 lambda)
 *   D       = 2 beta * sum over those plaquettes of 1/2 Tr U_p, the twist action Y; F = -log z = -log E[e^{-Y}]
 * L (space) and T (time, direction 0) must be even: the checkerboard update needs it.
 */
"use strict";

/* sfc32: a small, seeded random generator, so that every session can be replayed exactly. */
function makeRng(seed) {
  let a = seed >>> 0, b = 0x9e3779b9, c = 0x243f6a88, d = 1;
  const next = () => {
    const t = (((a + b) | 0) + d) | 0;
    d = (d + 1) | 0;
    a = b ^ (b >>> 9);
    b = (c + (c << 3)) | 0;
    c = (c << 21) | (c >>> 11);
    c = (c + t) | 0;
    return ((t >>> 0) + 0.5) / 4294967296;
  };
  for (let i = 0; i < 20; i++) next();
  return next;
}

class Lattice {
  constructor({ L = 4, T = L, beta = 2.3, lambda = 0, seed = 1, hot = false } = {}) {
    if (L % 2 || T % 2) throw new Error("L and T must be even");
    Object.assign(this, { L, T, beta, rng: makeRng(seed), sweeps: 0 });
    const V = (this.V = T * L * L * L);
    this.U = new Float64Array(16 * V); // U[4 * (4 * site + mu) + component]
    this.up = new Int32Array(4 * V);
    this.dn = new Int32Array(4 * V);
    this.time = new Int32Array(V);
    this.parity = [[], []];
    const dims = [T, L, L, L];
    const index = (x) => ((x[0] * L + x[1]) * L + x[2]) * L + x[3];
    for (let s = 0; s < V; s++) {
      const x = [Math.floor(s / L ** 3), Math.floor(s / L ** 2) % L, Math.floor(s / L) % L, s % L];
      this.time[s] = x[0];
      this.parity[(x[0] + x[1] + x[2] + x[3]) % 2].push(s);
      for (let m = 0; m < 4; m++) {
        const y = x.slice();
        y[m] = (x[m] + 1) % dims[m];
        this.up[4 * s + m] = index(y);
        y[m] = (x[m] + dims[m] - 1) % dims[m];
        this.dn[4 * s + m] = index(y);
        if (hot) this.U.set(this.randomUnit(), 4 * (4 * s + m));
        else this.U[4 * (4 * s + m)] = 1;
      }
    }
    this.sheet = []; // corner sites of the twisted plaquettes
    for (let i = 0; i < L * L; i++) this.sheet.push(i);
    this.onSheet = new Uint8Array(V);
    for (const s of this.sheet) this.onSheet[s] = 1;
    this.setLambda(lambda);
    this.staple = new Float64Array(4);
  }

  setLambda(lambda) {
    this.lambda = lambda;
    this.tilt = 1 - 2 * lambda;
  }

  randomUnit() {
    // Uniform point on the 3-sphere (Marsaglia).
    let a, b, c, d, s, t;
    do { a = 2 * this.rng() - 1; b = 2 * this.rng() - 1; s = a * a + b * b; } while (s >= 1);
    do { c = 2 * this.rng() - 1; d = 2 * this.rng() - 1; t = c * c + d * d; } while (t >= 1 || t === 0);
    const r = Math.sqrt((1 - s) / t);
    return [a, b, c * r, d * r];
  }

  /* Sum of the six staples around link (s, mu): the link's weight is exp(beta * 1/2 Tr(U V)). */
  computeStaple(s, mu) {
    const { U, up, dn, onSheet } = this;
    let v0 = 0, v1 = 0, v2 = 0, v3 = 0;
    const sm = up[4 * s + mu];
    for (let nu = 0; nu < 4; nu++) {
      if (nu === mu) continue;
      const twistPlane = mu + nu === 1;
      // Forward: U_nu(s+mu) U_mu(s+nu)^+ U_nu(s)^+
      let w = twistPlane && onSheet[s] ? this.tilt : 1;
      let i = 4 * (4 * sm + nu), j = 4 * (4 * up[4 * s + nu] + mu), k = 4 * (4 * s + nu);
      let a0 = U[i], a1 = U[i + 1], a2 = U[i + 2], a3 = U[i + 3];
      let b0 = U[j], b1 = -U[j + 1], b2 = -U[j + 2], b3 = -U[j + 3];
      let c0 = a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3, c1 = a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2;
      let c2 = a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1, c3 = a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0;
      b0 = U[k]; b1 = -U[k + 1]; b2 = -U[k + 2]; b3 = -U[k + 3];
      v0 += w * (c0 * b0 - c1 * b1 - c2 * b2 - c3 * b3);
      v1 += w * (c0 * b1 + c1 * b0 + c2 * b3 - c3 * b2);
      v2 += w * (c0 * b2 - c1 * b3 + c2 * b0 + c3 * b1);
      v3 += w * (c0 * b3 + c1 * b2 - c2 * b1 + c3 * b0);
      // Backward: U_nu(s+mu-nu)^+ U_mu(s-nu)^+ U_nu(s-nu)
      const sn = dn[4 * s + nu];
      w = twistPlane && onSheet[sn] ? this.tilt : 1;
      i = 4 * (4 * dn[4 * sm + nu] + nu); j = 4 * (4 * sn + mu); k = 4 * (4 * sn + nu);
      a0 = U[i]; a1 = -U[i + 1]; a2 = -U[i + 2]; a3 = -U[i + 3];
      b0 = U[j]; b1 = -U[j + 1]; b2 = -U[j + 2]; b3 = -U[j + 3];
      c0 = a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3; c1 = a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2;
      c2 = a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1; c3 = a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0;
      b0 = U[k]; b1 = U[k + 1]; b2 = U[k + 2]; b3 = U[k + 3];
      v0 += w * (c0 * b0 - c1 * b1 - c2 * b2 - c3 * b3);
      v1 += w * (c0 * b1 + c1 * b0 + c2 * b3 - c3 * b2);
      v2 += w * (c0 * b2 - c1 * b3 + c2 * b0 + c3 * b1);
      v3 += w * (c0 * b3 + c1 * b2 - c2 * b1 + c3 * b0);
    }
    const V = this.staple;
    V[0] = v0; V[1] = v1; V[2] = v2; V[3] = v3;
    return Math.sqrt(v0 * v0 + v1 * v1 + v2 * v2 + v3 * v3);
  }

  /* x0 on [-1, 1] with density exp(b x0) sqrt(1 - x0^2). */
  sampleX0(b) {
    const { rng } = this;
    if (b < 1.5) {
      for (;;) { // Creutz
        const r = rng(), x = 1 + Math.log(r + (1 - r) * Math.exp(-2 * b)) / Math.max(b, 1e-12);
        if (rng() ** 2 <= 1 - x * x) return x;
      }
    }
    for (;;) { // Kennedy and Pendleton
      const c = Math.cos(2 * Math.PI * rng());
      const d = -(Math.log(rng()) + c * c * Math.log(rng())) / (2 * b);
      if (d <= 2 && rng() ** 2 <= 1 - d) return 1 - 2 * d;
    }
  }

  heatbath() {
    const { U, staple, rng, beta } = this;
    for (let mu = 0; mu < 4; mu++) for (const sites of this.parity) for (const s of sites) {
      const k = this.computeStaple(s, mu), x0 = this.sampleX0(beta * k);
      const r = Math.sqrt(Math.max(0, 1 - x0 * x0)), z = 2 * rng() - 1, phi = 2 * Math.PI * rng();
      const q = r * Math.sqrt(1 - z * z), x1 = q * Math.cos(phi), x2 = q * Math.sin(phi), x3 = r * z;
      const b0 = staple[0] / k, b1 = -staple[1] / k, b2 = -staple[2] / k, b3 = -staple[3] / k;
      const i = 4 * (4 * s + mu);
      U[i] = x0 * b0 - x1 * b1 - x2 * b2 - x3 * b3;
      U[i + 1] = x0 * b1 + x1 * b0 + x2 * b3 - x3 * b2;
      U[i + 2] = x0 * b2 - x1 * b3 + x2 * b0 + x3 * b1;
      U[i + 3] = x0 * b3 + x1 * b2 - x2 * b1 + x3 * b0;
    }
  }

  /* U -> V^+ U^+ V^+ leaves the action unchanged and moves the link as far as it can go. */
  overrelax() {
    const { U, staple } = this;
    for (let mu = 0; mu < 4; mu++) for (const sites of this.parity) for (const s of sites) {
      const k = this.computeStaple(s, mu), i = 4 * (4 * s + mu);
      const v0 = staple[0] / k, v1 = -staple[1] / k, v2 = -staple[2] / k, v3 = -staple[3] / k;
      const u0 = U[i], u1 = -U[i + 1], u2 = -U[i + 2], u3 = -U[i + 3];
      const c0 = v0 * u0 - v1 * u1 - v2 * u2 - v3 * u3, c1 = v0 * u1 + v1 * u0 + v2 * u3 - v3 * u2;
      const c2 = v0 * u2 - v1 * u3 + v2 * u0 + v3 * u1, c3 = v0 * u3 + v1 * u2 - v2 * u1 + v3 * u0;
      const w0 = c0 * v0 - c1 * v1 - c2 * v2 - c3 * v3, w1 = c0 * v1 + c1 * v0 + c2 * v3 - c3 * v2;
      const w2 = c0 * v2 - c1 * v3 + c2 * v0 + c3 * v1, w3 = c0 * v3 + c1 * v2 - c2 * v1 + c3 * v0;
      const n = 1 / Math.sqrt(w0 * w0 + w1 * w1 + w2 * w2 + w3 * w3);
      U[i] = w0 * n; U[i + 1] = w1 * n; U[i + 2] = w2 * n; U[i + 3] = w3 * n;
    }
  }

  update(nOR = 2) {
    this.heatbath();
    for (let i = 0; i < nOR; i++) this.overrelax();
    this.sweeps++;
  }

  /* 1/2 Tr of the plaquette at site s in the plane (mu, nu), for links W. */
  plaq(s, mu, nu, W = this.U) {
    const { up } = this;
    const i = 4 * (4 * s + mu), j = 4 * (4 * up[4 * s + mu] + nu);
    const k = 4 * (4 * up[4 * s + nu] + mu), l = 4 * (4 * s + nu);
    const a0 = W[i], a1 = W[i + 1], a2 = W[i + 2], a3 = W[i + 3];
    const b0 = W[j], b1 = W[j + 1], b2 = W[j + 2], b3 = W[j + 3];
    // Both halves of the loop, then 1/2 Tr(P Q^+) = P . Q
    const p0 = a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3, p1 = a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2;
    const p2 = a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1, p3 = a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0;
    const c0 = W[l], c1 = W[l + 1], c2 = W[l + 2], c3 = W[l + 3];
    const d0 = W[k], d1 = W[k + 1], d2 = W[k + 2], d3 = W[k + 3];
    return p0 * (c0 * d0 - c1 * d1 - c2 * d2 - c3 * d3) + p1 * (c0 * d1 + c1 * d0 + c2 * d3 - c3 * d2)
      + p2 * (c0 * d2 - c1 * d3 + c2 * d0 + c3 * d1) + p3 * (c0 * d3 + c1 * d2 - c2 * d1 + c3 * d0);
  }

  meanPlaquette() {
    let sum = 0;
    for (let s = 0; s < this.V; s++)
      for (let mu = 0; mu < 4; mu++) for (let nu = mu + 1; nu < 4; nu++) sum += this.plaq(s, mu, nu);
    return sum / (6 * this.V);
  }

  /* The integrand of the twist free energy, D in the manuscript. */
  twistD() {
    let sum = 0;
    for (const s of this.sheet) sum += this.plaq(s, 0, 1);
    return 2 * this.beta * sum;
  }

  /* One APE step on the space-like links: average each link with its four spatial staples. */
  smear(W, alpha = 0.5) {
    const out = W.slice(), { up, dn } = this, q = new Float64Array(4);
    const mul3 = (i, si, j, sj, k, sk) => { // product of three links, s = -1 conjugates
      const a0 = W[i], a1 = si * W[i + 1], a2 = si * W[i + 2], a3 = si * W[i + 3];
      const b0 = W[j], b1 = sj * W[j + 1], b2 = sj * W[j + 2], b3 = sj * W[j + 3];
      const c0 = a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3, c1 = a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2;
      const c2 = a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1, c3 = a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0;
      const d0 = W[k], d1 = sk * W[k + 1], d2 = sk * W[k + 2], d3 = sk * W[k + 3];
      q[0] += c0 * d0 - c1 * d1 - c2 * d2 - c3 * d3;
      q[1] += c0 * d1 + c1 * d0 + c2 * d3 - c3 * d2;
      q[2] += c0 * d2 - c1 * d3 + c2 * d0 + c3 * d1;
      q[3] += c0 * d3 + c1 * d2 - c2 * d1 + c3 * d0;
    };
    for (let s = 0; s < this.V; s++) for (let mu = 1; mu < 4; mu++) {
      q.fill(0);
      for (let nu = 1; nu < 4; nu++) {
        if (nu === mu) continue;
        const sn = dn[4 * s + nu], sm = up[4 * s + mu];
        mul3(4 * (4 * s + nu), 1, 4 * (4 * up[4 * s + nu] + mu), 1, 4 * (4 * sm + nu), -1);
        mul3(4 * (4 * sn + nu), -1, 4 * (4 * sn + mu), 1, 4 * (4 * dn[4 * sm + nu] + nu), 1);
      }
      const i = 4 * (4 * s + mu);
      let n = 0;
      for (let c = 0; c < 4; c++) { q[c] = (1 - alpha) * W[i + c] + (alpha / 4) * q[c]; n += q[c] * q[c]; }
      n = 1 / Math.sqrt(n);
      for (let c = 0; c < 4; c++) out[i + c] = q[c] * n;
    }
    return out;
  }

  /* Zero-momentum operators per time slice after `steps` of smearing:
   * glue = sum of space-like plaquettes (scalar glueball, 0++),
   * flux = sums of Polyakov loops around each spatial direction (one unit of electric flux). */
  sliceOperators(steps = 4) {
    let W = this.U;
    for (let i = 0; i < steps; i++) W = this.smear(W);
    const { T, L, up } = this, glue = new Float64Array(T);
    const flux = [1, 2, 3].map(() => new Float64Array(T));
    for (let s = 0; s < this.V; s++)
      glue[this.time[s]] += this.plaq(s, 1, 2, W) + this.plaq(s, 1, 3, W) + this.plaq(s, 2, 3, W);
    const stride = [0, L * L, L, 1];
    for (let mu = 1; mu < 4; mu++) for (let s = 0; s < this.V; s++) {
      if (Math.floor(s / stride[mu]) % L) continue;
      let i = 4 * (4 * s + mu), a0 = W[i], a1 = W[i + 1], a2 = W[i + 2], a3 = W[i + 3];
      for (let y = up[4 * s + mu]; y !== s; y = up[4 * y + mu]) {
        i = 4 * (4 * y + mu);
        const b0 = W[i], b1 = W[i + 1], b2 = W[i + 2], b3 = W[i + 3];
        const c0 = a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3, c1 = a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2;
        const c2 = a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1;
        a3 = a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0; a0 = c0; a1 = c1; a2 = c2;
      }
      flux[mu - 1][this.time[s]] += a0;
    }
    return { glue, flux };
  }
}

/* ---------- the ghost quark: det M(U) for the Wilson-Dirac operator ---------- */

const GAMMA = [ // Euclidean gamma matrices, as [row -> column, real, imaginary]
  [[2, 1, 0], [3, 1, 0], [0, 1, 0], [1, 1, 0]],
  [[3, 0, -1], [2, 0, -1], [1, 0, 1], [0, 0, 1]],
  [[3, -1, 0], [2, 1, 0], [1, 1, 0], [0, -1, 0]],
  [[2, 0, -1], [3, 0, 1], [0, 0, 1], [1, 0, -1]],
];

/* log|det M| and the phase of det M. The manuscript's proposition: two quarks and one ghost
 * multiply the weight by (det M)^2 / |det M|^2, which is 1 exactly when det M is real.
 * breakIt adds i * breakIt to the mass. The determinant is then complex and the cancellation
 * fails: a control that shows the check is able to fail. */
function ghostDeterminant(lat, mass = 0.5, breakIt = 0) {
  const n = 8 * lat.V, re = new Float64Array(n * n), im = new Float64Array(n * n);
  const add = (r, c, x, y) => { re[r * n + c] += x; im[r * n + c] += y; };
  for (let i = 0; i < n; i++) { re[i * n + i] = mass + 4; im[i * n + i] = breakIt; }
  const hop = (s, t, i, dag, mu, sign) => { // -1/2 (1 + sign gamma_mu) (x) U
    const g = dag ? -1 : 1, u = lat.U;
    const a0 = u[i], a1 = g * u[i + 1], a2 = g * u[i + 2], a3 = g * u[i + 3];
    const col = [[[a0, a3], [a2, a1]], [[-a2, a1], [a0, -a3]]]; // a0 + i a.sigma
    for (let d = 0; d < 4; d++) for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) {
      const [x, y] = col[a][b], [e, gr, gi] = GAMMA[mu][d];
      add(8 * s + 2 * d + a, 8 * t + 2 * d + b, -0.5 * x, -0.5 * y);
      add(8 * s + 2 * d + a, 8 * t + 2 * e + b, -0.5 * sign * (gr * x - gi * y), -0.5 * sign * (gr * y + gi * x));
    }
  };
  for (let s = 0; s < lat.V; s++) for (let mu = 0; mu < 4; mu++) {
    const f = lat.up[4 * s + mu], b = lat.dn[4 * s + mu];
    hop(s, f, 4 * (4 * s + mu), false, mu, -1);
    hop(s, b, 4 * (4 * b + mu), true, mu, 1);
  }
  let logAbs = 0, phase = 0;
  for (let k = 0; k < n; k++) { // LU with partial pivoting
    let p = k, best = -1;
    for (let r = k; r < n; r++) {
      const v = re[r * n + k] ** 2 + im[r * n + k] ** 2;
      if (v > best) { best = v; p = r; }
    }
    if (p !== k) {
      phase += Math.PI;
      for (let c = k; c < n; c++) {
        const a = k * n + c, b = p * n + c;
        [re[a], re[b]] = [re[b], re[a]]; [im[a], im[b]] = [im[b], im[a]];
      }
    }
    const pr = re[k * n + k], pi = im[k * n + k];
    logAbs += 0.5 * Math.log(best); phase += Math.atan2(pi, pr);
    for (let r = k + 1; r < n; r++) {
      const xr = re[r * n + k], xi = im[r * n + k];
      if (xr === 0 && xi === 0) continue;
      const fr = (xr * pr + xi * pi) / best, fi = (xi * pr - xr * pi) / best;
      for (let c = k + 1; c < n; c++) {
        const a = k * n + c, b = r * n + c;
        re[b] -= fr * re[a] - fi * im[a];
        im[b] -= fr * im[a] + fi * re[a];
      }
    }
  }
  phase = Math.atan2(Math.sin(phase), Math.cos(phase));
  // |(det M)^2 / |det M|^2 - 1| = 2 |sin(phase)|
  return { logAbs, phase, sign: Math.cos(phase) > 0 ? 1 : -1, weightError: 2 * Math.abs(Math.sin(phase)) };
}

/* ---------- the shadow: an extra flat Z_2 field that no local observable can see ---------- */

/* Draw a random flat Z_2 field: pure gauge times a random holonomy in each direction. */
function flatField(lat) {
  const sig = new Int8Array(4 * lat.V), g = new Int8Array(lat.V), { L, up, rng } = lat;
  const hol = [0, 1, 2, 3].map(() => (rng() < 0.5 ? -1 : 1));
  for (let s = 0; s < lat.V; s++) g[s] = rng() < 0.5 ? -1 : 1;
  const stride = [L ** 3, L * L, L, 1], len = [lat.T, L, L, L];
  for (let s = 0; s < lat.V; s++) for (let mu = 0; mu < 4; mu++) {
    const last = Math.floor(s / stride[mu]) % len[mu] === len[mu] - 1;
    sig[4 * s + mu] = g[s] * g[up[4 * s + mu]] * (last ? hol[mu] : 1);
  }
  return { sig, hol };
}

/* The local check and the global one.
 * maxLocal: largest change the shadow makes to any plaquette (0 means invisible).
 * sheetProduct: product of sigma_p over a closed (0,1) torus. It is always +1; the twist
 * would need -1, so the twisted shadow has no allowed configuration and z = 0. */
function shadowCheck(lat) {
  const { sig, hol } = flatField(lat), { up, L, T } = lat;
  const sp = (s, m, n) => sig[4 * s + m] * sig[4 * up[4 * s + m] + n] * sig[4 * up[4 * s + n] + m] * sig[4 * s + n];
  let maxLocal = 0;
  for (let s = 0; s < lat.V; s++) for (let m = 0; m < 4; m++) for (let n = m + 1; n < 4; n++)
    maxLocal = Math.max(maxLocal, Math.abs((sp(s, m, n) - 1) * lat.plaq(s, m, n)));
  // The product rule holds for any Z_2 field, flat or not, so test it on noise.
  const noise = sig.map(() => (lat.rng() < 0.5 ? -1 : 1));
  let sheetProduct = 1;
  for (let t = 0; t < T; t++) for (let x = 0; x < L; x++) {
    const s = (t * L + x) * L * L;
    sheetProduct *= noise[4 * s] * noise[4 * up[4 * s] + 1] * noise[4 * up[4 * s + 1]] * noise[4 * s + 1];
  }
  return { maxLocal, sheetProduct, hol };
}

/* ---------- statistics ---------- */

/* Running mean with an error bar that allows for autocorrelation: values are averaged in bins,
 * and the number of bins stays between 16 and 32 by merging neighbours. */
class Running {
  constructor() { this.bins = []; this.size = 1; this.acc = 0; this.k = 0; this.n = 0; this.sum = 0; }
  push(x) {
    this.n++; this.sum += x; this.acc += x;
    if (++this.k < this.size) return;
    this.bins.push(this.acc / this.size); this.acc = 0; this.k = 0;
    if (this.bins.length === 32) {
      this.bins = Array.from({ length: 16 }, (_, i) => (this.bins[2 * i] + this.bins[2 * i + 1]) / 2);
      this.size *= 2;
    }
  }
  get mean() { return this.n ? this.sum / this.n : NaN; }
  get err() {
    const b = this.bins, m = b.reduce((a, x) => a + x, 0) / b.length;
    if (b.length < 4) return NaN;
    return Math.sqrt(b.reduce((a, x) => a + (x - m) ** 2, 0) / (b.length * (b.length - 1)));
  }
}

/* Correlators of time-slice operators, with jackknife errors on the effective mass
 * m(t) = log[C(t) / C(t+1)]. Rows are merged as in Running. */
class Correlator {
  constructor(T, subtract) { Object.assign(this, { T, subtract, half: T / 2, bins: [], size: 1, k: 0, n: 0, acc: null }); }
  push(slices) { // array of operators, each an array over time slices
    const { T, half } = this, row = new Float64Array(half + 2);
    for (const O of slices) for (let t = 0; t < T; t++) {
      row[half + 1] += O[t] / (T * slices.length);
      for (let d = 0; d <= half; d++) row[d] += (O[t] * O[(t + d) % T]) / (T * slices.length);
    }
    if (!this.acc) this.acc = new Float64Array(half + 2);
    row.forEach((x, i) => (this.acc[i] += x));
    this.n++;
    if (++this.k < this.size) return;
    this.bins.push(this.acc.map((x) => x / this.size)); this.acc = null; this.k = 0;
    if (this.bins.length === 64) {
      this.bins = Array.from({ length: 32 }, (_, i) => this.bins[2 * i].map((x, j) => (x + this.bins[2 * i + 1][j]) / 2));
      this.size *= 2;
    }
  }
  corr(mean) {
    const v = this.subtract ? mean[this.half + 1] ** 2 : 0;
    return Array.from({ length: this.half + 1 }, (_, d) => mean[d] - v);
  }
  jackknife(f) {
    const n = this.bins.length;
    if (n < 8) return { value: NaN, err: NaN };
    const tot = new Float64Array(this.half + 2);
    for (const b of this.bins) b.forEach((x, i) => (tot[i] += x));
    const value = f(this.corr(tot.map((x) => x / n)));
    const jk = this.bins.map((b) => f(this.corr(tot.map((x, i) => (x - b[i]) / (n - 1)))));
    const m = jk.reduce((a, x) => a + x, 0) / n;
    return { value, err: Math.sqrt(((n - 1) / n) * jk.reduce((a, x) => a + (x - m) ** 2, 0)) };
  }
  mass(t) { return this.jackknife((c) => Math.log(c[t] / c[t + 1])); }
  ratio(t) { return this.jackknife((c) => c[t] / c[0]); }
}

/* ---------- the twist cost as a logarithm of expectations ---------- */

/* F = -log E[e^{-Y}], with Y the twist action. One step from lambda = 0 to 1 is hopeless, so the
 * path is cut into steps ("vertebrae") between neighbouring lattices i and i+1, d = step length:
 *   forward   -log E_i[e^{-d Y}]                              seen from the less twisted side
 *   reverse   +log E_{i+1}[e^{+d Y}]                          seen from the more twisted side
 *   middle    log E_{i+1}[e^{+d Y/2}] - log E_i[e^{-d Y/2}]   both sides meet half way
 * Each one is exact on average over infinite data. No mean of Y and no quadrature is used.
 * The path starts at 0 and ends at 1, outside the outermost lattices; those two end pieces
 * can be seen from one side only. */
class TwistSpine {
  constructor(lambdas) {
    this.x = lambdas;
    const K = lambdas.length;
    this.before = lambdas.map((x, i) => x - (i ? lambdas[i - 1] : 0));
    this.after = lambdas.map((x, i) => (i < K - 1 ? lambdas[i + 1] : 1) - x);
    // Per lattice: E[e^{+bY}], E[e^{+bY/2}], E[e^{-aY}], E[e^{-aY/2}], b and a the steps either side
    this.nodes = lambdas.map(() => ({ bins: [], size: 1, k: 0, n: 0, acc: new Float64Array(4) }));
  }
  push(i, Y) {
    const q = this.nodes[i], b = this.before[i], a = this.after[i];
    q.acc[0] += Math.exp(b * Y); q.acc[1] += Math.exp((b * Y) / 2);
    q.acc[2] += Math.exp(-a * Y); q.acc[3] += Math.exp((-a * Y) / 2);
    q.n++;
    if (++q.k < q.size) return;
    q.bins.push(q.acc.map((v) => v / q.size)); q.acc = new Float64Array(4); q.k = 0;
    if (q.bins.length === 64) {
      q.bins = Array.from({ length: 32 }, (_, j) => q.bins[2 * j].map((v, c) => (v + q.bins[2 * j + 1][c]) / 2));
      q.size *= 2;
    }
  }
  /* f maps the four means of lattice i to a number; returns its value and jackknife error. */
  node(i, f) {
    const B = this.nodes[i].bins, n = B.length;
    if (n < 8) return { value: NaN, err: NaN };
    const tot = new Float64Array(4);
    for (const b of B) b.forEach((v, c) => (tot[c] += v));
    const jk = B.map((b) => f(tot.map((v, c) => (v - b[c]) / (n - 1)))), m = jk.reduce((a, v) => a + v, 0) / n;
    const full = f(tot.map((v) => v / n));
    return { value: n * full - (n - 1) * m, err: Math.sqrt(((n - 1) / n) * jk.reduce((a, v) => a + (v - m) ** 2, 0)) };
  }
  /* Sums over independent lattices, so errors add in quadrature. */
  total(f) {
    let value = 0, v = 0;
    this.x.forEach((_, i) => { const r = this.node(i, (m) => f(m, i)); value += r.value; v += r.err ** 2; });
    return { value, err: Math.sqrt(v) };
  }
  results() {
    const last = this.x.length - 1, L = Math.log;
    return {
      middle: this.total((m, i) => (i ? L(m[1]) : L(m[0])) - (i < last ? L(m[3]) : L(m[2]))),
      forward: this.total((m, i) => (i ? 0 : L(m[0])) - L(m[2])),
      reverse: this.total((m, i) => L(m[0]) - (i < last ? 0 : L(m[2]))),
      gap: this.total((m, i) => (i < last ? -L(m[2]) : 0) - (i ? L(m[0]) : 0)), // forward - reverse
    };
  }
  vertebrae() {
    const out = [], q = (a, b) => Math.hypot(a, b);
    for (let i = 0; i < this.x.length - 1; i++) {
      const f = this.node(i, (m) => -Math.log(m[2])), r = this.node(i + 1, (m) => Math.log(m[0]));
      const a = this.node(i, (m) => -Math.log(m[3])), b = this.node(i + 1, (m) => Math.log(m[1]));
      out.push({ from: this.x[i], to: this.x[i + 1], forward: [f.value, f.err], reverse: [r.value, r.err],
        middle: [a.value + b.value, q(a.err, b.err)] });
    }
    return out;
  }
}

/* Gauss-Legendre nodes and weights on [0, 1]; ten nodes reproduce the manuscript's table. */
function gaussLegendre(n) {
  const x = [], w = [];
  for (let i = 0; i < n; i++) {
    let z = Math.cos((Math.PI * (i + 0.75)) / (n + 0.5)), d = 1;
    for (let it = 0; it < 50; it++) {
      let p0 = 1, p1 = 0;
      for (let j = 0; j < n; j++) [p0, p1] = [((2 * j + 1) * z * p0 - j * p1) / (j + 1), p0];
      d = (n * (z * p0 - p1)) / (z * z - 1);
      const step = p0 / d;
      z -= step;
      if (Math.abs(step) < 1e-15) break;
    }
    x.push((1 - z) / 2); w.push(1 / ((1 - z * z) * d * d));
  }
  return { x, w };
}

const api = { makeRng, Lattice, ghostDeterminant, flatField, shadowCheck, Running, Correlator, TwistSpine, gaussLegendre };
if (typeof module !== "undefined") module.exports = api;
