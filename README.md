# Quark notebooks

Weigh quarks yourself, with real proton collisions from CERN.

Four short Python notebooks take muon pairs recorded by the CMS detector in 2011 and extract the mean mass of the particles they came from: charm (the J/psi), bottom (the Upsilon) and the Z boson. The last chapter turns to pentaquarks.

| Chapter | What you do |
|---|---|
| [1. Meet the quarks](book/01_meet_the_quarks.ipynb) | Turn two muons into one mass, and find the quirks in the data |
| [2. Weighing charm](book/02_weighing_charm.ipynb) | See why a plain average fails, and fit the mean instead |
| [3. Weighing bottom](book/03_weighing_bottom.ipynb) | Use charm to calibrate the detector, then predict bottom |
| [4. Exotic baryons](book/04_exotic_baryons.ipynb) | Average two experiments, and look for a pattern in five pentaquarks |

## Results

Masses in MeV. The first error is statistical, the second comes from changing the fit model.

| Quantity | This repository | Accepted (PDG 2025) |
|---|---|---|
| J/psi, raw | 3093.36 ± 0.35 ± 0.18 | 3096.900 |
| Upsilon(1S), raw | 9449.5 ± 2.3 ± 0.1 | 9460.40 |
| **Upsilon(1S), calibrated with the J/psi** | **9460.3 ± 2.6** | **9460.40** |
| Upsilon 2S − 1S | 559.5 ± 7.0 ± 0.6 | 563.0 |
| Upsilon 3S − 1S | 883.9 ± 9.9 ± 1.2 | 894.7 |
| Z, effective peak only | 90829 ± 30 ± 28 | 91188.0 |
| Pcs(4459) pentaquark, LHCb and Belle combined | 4466.1 ± 6.4 | none quoted here |

**What these are not.** They are teaching results, not measurements for citation. The raw masses are about 0.1% low because the files carry uncalibrated track momenta. The Z number is lower still because photon radiation is not modelled. The errors leave out detector effects such as alignment and how the calibration varies with momentum. These are masses of bound states, not of free quarks, which nobody has isolated.

## Run it

```bash
pip install -e ".[test,bench,book]"
pytest                                  # tests
pytest benchmarks --benchmark-only      # timings
python scripts/run_book.py --check      # run every chapter, compare with the committed output
python -m quarkmean.report              # all numbers, as JSON
```

The data files are in the repository, so nothing is downloaded at run time.

## What CI checks

- **Tests**, on three Python versions: data checksums, our masses against the ones CMS published, invariance under boosts and rotations, honest fit errors (200 pseudo-experiments per fit), and results against accepted values.
- **Book**: every notebook runs from scratch and must print what is committed. The HTML pages are saved as an artifact.
- **Benchmarks**: timings are saved as an artifact. They do not gate the build, because shared runners are noisy.

## Data and credit

- Dimuon files: Thomas McCauley (2017), *Events with two muons from the CMS 2011 data*, [CERN Open Data record 545](https://opendata.cern.ch/record/545), released under CC0 for education and outreach. The copies here came from [cms-jupyter-materials-english](https://github.com/cms-opendata-education/cms-jupyter-materials-english) at commit `fd23734`, and are compressed but otherwise unchanged.
- Pentaquark masses: LHCb and Belle/Belle II papers, cited next to each number in [`exotics.py`](src/quarkmean/exotics.py).
- Neither CERN nor CMS endorses this work.

Code is under the Apache 2.0 licence.
