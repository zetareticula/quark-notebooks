/* A live session: four instruments that emit one structured event per observation.
 *
 * Event: { seq, name, value, err, n, ref, refErr, pull, status, sweeps }
 *   status "ok"       the check passes
 *          "warming"  not enough data to judge
 *          "alert"    the check fails
 * docs/METRICS.md lists every name, its unit and its pass rule.
 */
"use strict";
if (typeof require !== "undefined") {
  Object.assign(globalThis, require("./engine.js"), require("./paper.js"), require("./recorded.js"));
}

const MAX_PULL = 4; // statistical checks alert beyond this many combined standard errors

class Session {
  constructor({ seed = 20261221, emit = () => {}, twistL = 4, glueL = 6, glueT = 8, smear = 4, breakGhost = 0 } = {}) {
    Object.assign(this, { seed, emitRaw: emit, seq: 0, smear, breakGhost, twistL });
    const beta = PAPER.beta;
    // 1. Glueball instrument: one untwisted lattice.
    this.glue = new Lattice({ L: glueL, T: glueT, beta, seed });
    this.glueWarm = 200;
    this.plaq = new Running();
    this.glueC = new Correlator(glueT, true);
    this.fluxC = new Correlator(glueT, false);
    // 2. Twist instrument: ten lattices, one per Gauss-Legendre node.
    this.nodes = gaussLegendre(10);
    this.twist = this.nodes.x.map((lambda, i) => ({
      lat: new Lattice({ L: twistL, beta, lambda, seed: seed + 101 * (i + 1) }), run: new Running(), warm: 200,
    }));
    this.spine = new TwistSpine(this.nodes.x);
    // 3. and 4. Ghost and shadow act on a small companion lattice.
    this.small = new Lattice({ L: 2, beta, seed: seed + 7 });
    this.ghostMax = 0; this.ghostN = 0; this.shadowMax = 0; this.shadowBad = 0; this.shadowN = 0;
  }

  emit(name, value, extra = {}) {
    const e = { seq: ++this.seq, name, value, err: null, n: null, ref: null, refErr: null, pull: null, status: "ok", ...extra };
    if (e.ref !== null && Number.isFinite(e.err)) {
      e.pull = (value - e.ref) / Math.hypot(e.err, e.refErr || 0);
      if (Math.abs(e.pull) > MAX_PULL) e.status = "alert";
    }
    if (!Number.isFinite(value) || (e.err !== null && !Number.isFinite(e.err))) e.status = "warming";
    this.emitRaw(e);
    return e;
  }

  stepGlue(n = 10) {
    const { glue } = this;
    for (let i = 0; i < n; i++) {
      glue.update(2);
      if (glue.sweeps <= this.glueWarm) continue;
      const o = glue.sliceOperators(this.smear);
      this.plaq.push(glue.meanPlaquette());
      this.glueC.push([o.glue]); this.fluxC.push(o.flux);
    }
  }
  reportGlue() {
    const N = this.plaq.n, s = this.glue.sweeps, a = PAPER.aSqrtSigma.value;
    if (!N) return this.emit("ym_warmup_fraction", s / this.glueWarm, { status: "warming", sweeps: s });
    this.emit("ym_plaquette", this.plaq.mean, {
      err: this.plaq.err, n: N, sweeps: s, ref: PAPER.plaquette.value, refErr: PAPER.plaquette.err });
    // The long run is a fair reference only for the same lattice.
    const r = RECORDED.glueLive, same = r && r.L === this.glue.L && r.T === this.glue.T;
    for (const t of [0, 1]) {
      const m = this.glueC.mass(t);
      this.emit(`ym_glueball_mass_t${t}`, m.value / a, { err: m.err / a, n: N, sweeps: s,
        ref: same ? r.glueMass[t][0] / a : null, refErr: same ? r.glueMass[t][1] / a : null });
    }
    const f = this.fluxC.mass(1);
    this.emit("ym_flux_energy", f.value, { err: f.err, n: N, sweeps: s });
  }

  stepTwist(n = 20) {
    this.twist.forEach((x, j) => {
      for (let i = 0; i < n; i++) {
        x.lat.update(2);
        if (x.lat.sweeps <= x.warm) continue;
        const Y = x.lat.twistD();
        x.run.push(Y); this.spine.push(j, Y);
      }
    });
  }
  /* The mean of Y summed by quadrature: the manuscript's route, kept as a cross-check. */
  quadrature() {
    let value = 0, v = 0;
    this.twist.forEach((x, i) => { value += this.nodes.w[i] * x.run.mean; v += (this.nodes.w[i] * x.run.err) ** 2; });
    return { value, err: Math.sqrt(v) };
  }
  reportTwist() {
    const n = this.twist[0].run.n, ref = PAPER.twist[this.twistL], r = this.spine.results(), z = Math.exp(-r.middle.value);
    const against = { n, ref: ref ? ref.value : null, refErr: ref ? ref.err : null }, q = this.quadrature();
    this.emit("ym_twist_free_energy", r.middle.value, { err: r.middle.err, ...against });
    this.emit("ym_twist_forward", r.forward.value, { err: r.forward.err, n });
    this.emit("ym_twist_reverse", r.reverse.value, { err: r.reverse.err, n });
    this.emit("ym_twist_reversal_gap", r.gap.value, { err: r.gap.err, n, ref: 0, refErr: 0 });
    this.emit("ym_twist_quadrature", q.value, { err: q.err, ...against });
    this.emit("ym_flux_probability", (1 - z) / 2, { err: (z * r.middle.err) / 2, n });
    return { slope: this.twist.map((x) => ({ lambda: x.lat.lambda, mean: x.run.mean, err: x.run.err })), vertebrae: this.spine.vertebrae() };
  }

  stepExtras(n = 1) {
    for (let i = 0; i < n; i++) {
      for (let k = 0; k < 5; k++) this.small.update(1);
      const g = ghostDeterminant(this.small, 0.5, this.breakGhost), s = shadowCheck(this.small);
      this.ghostMax = this.breakGhost ? g.weightError : Math.max(this.ghostMax, g.weightError);
      this.ghostN++; this.shadowN++;
      this.shadowMax = Math.max(this.shadowMax, s.maxLocal);
      if (s.sheetProduct !== 1) this.shadowBad++;
    }
  }
  reportExtras() {
    this.emit("ghost_weight_error", this.ghostMax, { n: this.ghostN, status: this.ghostMax < 1e-10 ? "ok" : "alert" });
    this.emit("shadow_local_change", this.shadowMax, { n: this.shadowN, status: this.shadowMax === 0 ? "ok" : "alert" });
    this.emit("shadow_twisted_configs", this.shadowBad, { n: this.shadowN, status: this.shadowBad === 0 ? "ok" : "alert" });
  }
}

if (typeof module !== "undefined") module.exports = { Session, MAX_PULL };

/* node dashboard/session.js --rounds 50 [--glue 8x8] [--twist 6] [--seed n] [--every 10]
 * writes one JSON event per line; --prom FILE also writes the last values in Prometheus text format. */
if (typeof require !== "undefined" && require.main === module) {
  const opt = (k, d) => { const i = process.argv.indexOf("--" + k); return i < 0 ? d : process.argv[i + 1]; };
  const [glueL, glueT] = opt("glue", "6x8").split("x").map(Number);
  const last = {}, only = opt("only", "all");
  const emit = (e) => { last[e.name] = e; console.log(JSON.stringify(e)); };
  const S = new Session({ seed: +opt("seed", 20261221), twistL: +opt("twist", 4), glueL, glueT, emit, breakGhost: +opt("break-ghost", 0) });
  const rounds = +opt("rounds", 50), every = +opt("every", 10);
  for (let r = 1; r <= rounds; r++) {
    if (only !== "twist") S.stepGlue();
    if (only !== "glue") S.stepTwist();
    S.stepExtras();
    if (r % every && r !== rounds) continue;
    if (only !== "twist") S.reportGlue();
    if (only !== "glue") S.reportTwist();
    S.reportExtras();
  }
  const prom = opt("prom", null);
  if (prom) require("fs").writeFileSync(prom, Object.values(last).map((e) =>
    `# TYPE ${e.name} gauge\n${e.name} ${e.value}\n` + (e.err === null ? "" : `${e.name}_error ${e.err}\n`)
    + `${e.name}_healthy ${e.status === "alert" ? 0 : 1}\n`).join(""));
  const full = opt("dump", null);
  if (full) require("fs").writeFileSync(full, JSON.stringify({
    glue: { L: glueL, T: glueT, beta: PAPER.beta, smear: S.smear, n: S.plaq.n, plaquette: [S.plaq.mean, S.plaq.err],
      glueRatio: Array.from({ length: S.glueC.half + 1 }, (_, t) => Object.values(S.glueC.ratio(t))),
      glueMass: [0, 1, 2].map((t) => Object.values(S.glueC.mass(t))),
      fluxMass: [0, 1, 2, 3].map((t) => Object.values(S.fluxC.mass(t))) },
    twist: { L: S.twistL, beta: PAPER.beta, nodes: S.twist.map((x) => [x.lat.lambda, x.run.mean, x.run.err, x.run.n]),
      quadrature: S.quadrature(), log: S.spine.results(), vertebrae: S.spine.vertebrae() } }, null, 1));
  process.exitCode = Object.values(last).some((e) => e.status === "alert") ? 1 : 0;
}
