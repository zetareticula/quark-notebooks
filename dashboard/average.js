/* Inverse-variance mean with asymmetric errors and the Particle Data Group's scale factor.
 * Same method as src/quarkmean/averages.py; a test holds the two together.
 * rows: [value, error up, error down] */
"use strict";
function weightedMean(rows) {
  const at = (m) => rows.map(([v, up, dn]) => (m > v ? up : m < v ? dn : (up + dn) / 2));
  const mean = (s) => rows.reduce((a, [v], i) => a + v / s[i] ** 2, 0) / s.reduce((a, x) => a + x ** -2, 0);
  let m = mean(rows.map(([, up, dn]) => (up + dn) / 2)), prev = m, settled = false;
  for (let i = 0; i < 200 && !settled; i++) {
    const next = mean(at(m));
    settled = Math.abs(next - m) < 1e-10 * Math.max(1, Math.abs(m));
    prev = m; m = next;
  }
  if (!settled) m = (m + prev) / 2;
  const s = at(m), chi2 = rows.reduce((a, [v], i) => a + ((v - m) / s[i]) ** 2, 0);
  const scale = rows.length > 1 ? Math.max(1, Math.sqrt(chi2 / (rows.length - 1))) : 1;
  return { mean: m, err: scale / Math.sqrt(s.reduce((a, x) => a + x ** -2, 0)), chi2, scale };
}
if (typeof module !== "undefined") module.exports = { weightedMean };
