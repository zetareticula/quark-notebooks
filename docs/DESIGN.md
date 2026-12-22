# Design: turning the manuscript into something you can watch

Written for a reader who has not opened the manuscript. It fixes what we compute, how we judge it, and what a pass would and would not show.

Source: *Spectral Isolation, Area-Law Decay, and the Continuum Limit of a Class of Compact Non-Abelian Lattice Field Theories in Four Dimensions*, version 35, release r16. Statement numbers below are from that release.

## What the manuscript claims, in four lines

1. **Proved:** exact identities, results on very coarse grids, and several no-go theorems.
2. **Conditional:** the mass gap and confinement follow *if* certain uniform estimates hold.
3. **Open:** those estimates, for ever finer grids (Hypotheses 0.1 and 0.2). The mass gap is not proved.
4. **Cited:** the glueball mass in physical units, from other people's simulations.

## From statement to measurement

| Statement | What we compute | Pass rule | What a pass does not show |
|---|---|---|---|
| A ghost quark cancels exactly (Prop. 16.10, Cor. 16.11) | The factor (det M)²/abs(det M)² on simulated fields | Within 10⁻¹⁰ of 1 | Anything about the gap |
| The shadow has the same local physics (Thm 3.87, Prop. 16.1) | Change in every plaquette when a random flat Z₂ field is added | Exactly 0 | Larger loops are covered by the proof, not by this check |
| The shadow admits no twisted field (Thm 3.87) | Product of hidden signs over a closed surface | Always +1 | |
| Twist cost, Table 15 and the twist table | F = −log E[e^(−Y)] on 4⁴, β = 2.3, in nine steps measured forward and in reverse. The mean-of-Y quadrature is a cross-check | Within 4 combined errors of 0.814 ± 0.025 | Behaviour on finer grids |
| Average plaquette, `mc_su2.json` | Average over a 6³ × 8 lattice | Within 4 combined errors of 0.6030 ± 0.0007 | |
| Glueball calibration (section 0.3.2) | SU(2) scalar mass from smeared plaquette correlators | Within 4 combined errors of our own long run | The SU(3) number, or the limit of a fine grid |

## Why the twist cost is a logarithm

The definition is F = −log E[e^(−Y)], with Y the twist action (f(λ) = log E[e^(−λY)] in Remark 3.22, with F = −f(1)). The average of Y is only the slope of f. Early versions of this project summed that slope and never touched the exponential. The two agree on perfect data, but a sum of slopes cannot reveal poor overlap between stages.

Now each step between neighbouring lattices is computed from exponentials twice, from the less twisted side and from the more twisted side. The second is the first with the roles of the two measures exchanged. If a step were too long, the two would disagree, and `ym_twist_reversal_gap` would show it.

## Three ideas people expect to give a glueball mass

- **The ghost quark** cannot. It leaves every gluon average unchanged, so its glueball mass is the ordinary one (Remark 16.12).
- **The shadow** cannot. All its local averages are the ordinary ones. It differs only in the twist.
- **“Shadow polymer”** is not a term in the manuscript. We read it as the polymer expansion of the shadow theory. Its polymers carry hidden signs that cancel, so it is the ordinary expansion.

The glueball mass therefore has one source here, the ordinary simulation, shown once and marked as unchanged for the other two.

## How CERN comes in

Colliders see a world with light quarks, and the manuscript's theory has none. We use one shared quantity, the string tension:

CMS dimuon data → level spacings of charm and bottom → string tension → times the lattice ratio 3.405 → scalar glueball mass → compare with f0(1500) and f0(1710), as measured by WA102 at CERN.

This tests a calibration. No collider result can confirm or refute the theorems.

The top quark enters as a limit case. It decays in about 5 × 10⁻²⁵ s, before a string of the measured tension can form, so it is weighed almost bare. Its mass here is an average of published results, recomputed live in the page.

## Parts

| Part | Job |
|---|---|
| `dashboard/engine.js` | The simulation. Used by the browser, the tests and the long runs alike |
| `dashboard/session.js` | Four instruments that emit events; also a command-line program |
| `src/quarkmean/lattice.py` | A second implementation in NumPy, used to check the first |
| `src/quarkmean/cornell.py` | CMS spacings to string tension to glueball |
| `book/` | The introduction, chapter by chapter |
| `src/quarkmean/top.py`, `dashboard/average.js` | Top quark averages, in Python and in the page; a test holds them together |
| `scripts/build_site.py` | Puts dashboard, recorded runs and book together |

## Limits we accept

- One grid spacing and small boxes. Good for checking code and teaching, not for physics results.
- SU(2), as in the manuscript's own numerical section, not the SU(3) of the real world.
- The ghost check runs on a 2⁴ lattice, because the determinant is costly.
- Alerts at 4 errors. With repeated looks at random data, a lone alert is still possible.
