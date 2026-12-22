# Yang–Mills, live

**See the glue that holds quarks together, running in your browser.**

This is the hands-on companion to [yang-mills-vortex](https://github.com/zetareticula/yang-mills-vortex), a map of routes toward the mass gap and confinement, with every step marked as proved, conditional or open. It covers version 35, release r16, of the manuscript. You can read it, run it and watch it.

- **Dashboard.** A small gluon simulation runs in your browser and streams its measurements, with errors, checks and an event log.
- **Book.** Six short notebooks explain what the dashboard shows. Five more cover the quarks and the CERN data.
- **Plan.** [docs/DESIGN.md](docs/DESIGN.md) says what each statement in the manuscript lets us measure. [docs/METRICS.md](docs/METRICS.md) lists every metric and its rule.

**Status.** The manuscript labels each step proved, conditional or open. The key uniform estimates are among the open ones. Everything below runs at one grid spacing, so it checks code, exact identities and calibrations. It does not test those estimates.

## What we found

| Check | This repository | Reference |
|---|---|---|
| Average plaquette, β = 2.3 | 0.6027 ± 0.0001 (6³ × 8) | 0.6030 ± 0.0007 (6⁴), manuscript |
| Cost of a twist, F = −log E[e^(−Y)], 4⁴ | 0.850 ± 0.013 | 0.814 ± 0.025, manuscript (1.3 errors apart) |
| The same, forward and in reverse | 0.875 ± 0.024, 0.860 ± 0.026 | each other |
| Cost of a twist, 6⁴ | 0.064 ± 0.048 | 0.126 ± 0.044, manuscript (1.0 errors apart) |
| Table 15, 4⁴, stage λ = 0.574 | −10.43 ± 0.04; ten fresh runs of the manuscript's own code give −10.44 ± 0.03 | −10.70 ± 0.08, manuscript, which looks like an unlucky draw |
| Glueball mass, SU(2), 8⁴, first and second time step | 3.87 ± 0.03, 3.24 ± 0.11 √σ | 3.781 ± 0.023 √σ on an infinitely fine grid, published |
| Ghost quark factor | 1, to 10⁻¹⁵ | exactly 1, Proposition 16.10 |
| Shadow, change to any plaquette | 0 | exactly 0, Theorem 3.87 |
| Top quark mass, 2020 inputs | 172.76 ± 0.30 GeV | 172.76 ± 0.30 GeV, PDG 2020 |
| Top quark mass, 2026 inputs | 172.60 ± 0.26 GeV | 172.60 ± 0.27 GeV, PDG 2026 |
| String tension √σ from CMS level spacings | 421 ± 17 MeV | 485 ± 6 MeV, lattice scale cited in the manuscript |
| Scalar glueball from that | 1433 ± 59 MeV | f0(1500) at 1501 ± 7 and f0(1710) at 1700 ± 15 MeV, WA102 at CERN |

**Neither the ghost quark nor the shadow gives its own glueball estimate.** The manuscript proves that both leave it unchanged.

The CERN rows test a calibration, not a theorem. The string tension comes from a simple non-relativistic model, and its error covers only the choice of quark masses and the data.

## Run it

```bash
pip install -e ".[test,bench,book]"     # Python 3.11 or later; the engine also needs Node.js
python scripts/build_site.py            # dashboard and book, into build/site
python -m http.server -d build/site     # then open http://localhost:8000
node dashboard/session.js --rounds 100  # a session in the terminal, one JSON event per line
pytest                                  # tests
pytest benchmarks --benchmark-only      # timings
python scripts/run_book.py --check      # run every chapter, compare with the committed output
```

The recorded runs in `data/runs` came from `session.js` with these options:

| File | Options |
|---|---|
| `glue8.json` | `--only glue --glue 8x8 --rounds 2400` |
| `glue6.json` | `--only glue --glue 6x8 --rounds 4000 --seed 424242` |
| `twist4_a.json`, `twist4_b.json` | `--only twist --twist 4 --rounds 2500 --seed 101`, and `--seed 202` |
| `table15_rerun.json` | the manuscript's `twist.py`, original seed and ten fresh ones |
| `twist6.json` | `--only twist --twist 6 --rounds 1000 --seed 303` |

## Data and credit

- Dimuon files: Thomas McCauley (2017), *Events with two muons from the CMS 2011 data*, [CERN Open Data record 545](https://opendata.cern.ch/record/545), released under CC0 for education and outreach. The copies here came from [cms-jupyter-materials-english](https://github.com/cms-opendata-education/cms-jupyter-materials-english) at commit `fd23734`, and are compressed but otherwise unchanged.
- Glueball ratios: A. Athenodorou and M. Teper, [arXiv:2007.06422](https://arxiv.org/abs/2007.06422) and [arXiv:2106.00364](https://arxiv.org/abs/2106.00364).
- WA102 masses: table 7 of [arXiv:hep-ex/0308010](https://arxiv.org/abs/hep-ex/0308010).
- Pentaquark masses: LHCb and Belle/Belle II papers, cited in [`exotics.py`](src/quarkmean/exotics.py).
- Top quark masses: Particle Data Group listings, 2020 and 2026. The top rows repeat published averages; no top events were analysed here.
- NA49 claim and E690 search at 1862 MeV: [hep-ex/0310014](https://arxiv.org/abs/hep-ex/0310014) and [hep-ex/0507056](https://arxiv.org/abs/hep-ex/0507056), Physical Review Letters 95 (2005) 152001.
- Neither CERN nor CMS endorses this work.

Code is under the Apache 2.0 licence.
