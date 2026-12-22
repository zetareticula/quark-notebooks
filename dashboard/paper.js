/* Reference values. "source" says who is responsible for each number. */
"use strict";
const PAPER = {
  beta: 2.3,
  plaquette: { value: 0.60302, err: 0.00071, source: "Manuscript, figs/mc_su2.json, 6^4, beta 2.3" },
  aSqrtSigma: { value: 0.368, source: "Manuscript, section Numerical record (literature value)" },
  twist: {
    4: { value: 0.814, err: 0.025, source: "Manuscript, tab_v34_twist.tex, 4^4" },
    6: { value: 0.126, err: 0.044, source: "Manuscript, tab_v34_twist.tex, 6^4" },
  },
  // Manuscript, tab_v34_D.tex, column beta 2.3, 4^4: value and error at the ten nodes
  twistNodes: [[44.39, 0.03], [42.30, 0.03], [37.87, 0.05], [29.55, 0.06], [13.94, 0.10],
    [-10.70, 0.08], [-28.06, 0.09], [-37.10, 0.05], [-41.78, 0.05], [-44.02, 0.04]],
  glueball: {
    su2: { value: 3.781, err: 0.023, source: "Athenodorou and Teper, arXiv:2106.00364, table 23" },
    su3: { value: 3.405, err: 0.021, source: "Athenodorou and Teper, arXiv:2007.06422, cited in the manuscript" },
    sqrtSigmaMeV: { value: 485, err: 6, source: "same" },
  },
};
if (typeof module !== "undefined") module.exports = { PAPER };
