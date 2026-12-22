/* Runs a Session off the main thread and posts what it sees. */
"use strict";
importScripts("engine.js", "paper.js", "recorded.js", "session.js");
let S = null, paused = false, token = 0;

function slice() { // action density on a (x2, x3) sheet of the glueball lattice, plane by plane
  const { glue } = S, { L, T } = glue, out = new Float32Array(T * L * L);
  for (let t = 0; t < T; t++) for (let a = 0; a < L; a++) for (let b = 0; b < L; b++) {
    const s = ((t * L) * L + a) * L + b;
    let e = 0;
    for (let m = 0; m < 4; m++) for (let n = m + 1; n < 4; n++) e += 1 - glue.plaq(s, m, n);
    out[(t * L + a) * L + b] = e / 6;
  }
  return { L, T, data: out };
}

function loop(mine) {
  if (mine !== token) return;
  if (paused) return void setTimeout(loop, 200, mine);
  const t0 = performance.now(), before = S.seq;
  while (performance.now() - t0 < 500) { S.stepGlue(4); S.stepTwist(4); }
  S.stepExtras();
  S.reportGlue();
  const tw = S.twist[0].run.n ? S.reportTwist() : { slope: [], vertebrae: [] };
  S.reportExtras();
  const links = 4 * (S.glue.V * S.glue.sweeps + 10 * S.twist[0].lat.V * S.twist[0].lat.sweeps);
  postMessage({ type: "tick", nodes: tw.slope, spine: tw.vertebrae, slice: slice(), events: S.seq - before, ms: performance.now() - t0,
    sweeps: S.glue.sweeps + S.twist.reduce((a, x) => a + x.lat.sweeps, 0), links });
  setTimeout(loop, 150, mine); // leave the phone some rest
}

onmessage = ({ data }) => {
  if (data.type === "start") {
    paused = false;
    S = new Session({ seed: data.seed, emit: (e) => postMessage({ type: "event", e }) });
    loop(++token);
  }
  if (data.type === "pause") paused = data.on;
  if (data.type === "break" && S) { S.breakGhost = data.on ? 0.1 : 0; S.ghostMax = 0; }
};
