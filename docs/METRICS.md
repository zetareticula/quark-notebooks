# Metrics

Each observation is one JSON event:

```json
{"seq": 25, "name": "ym_plaquette", "value": 0.6043, "err": 0.0012, "n": 50,
 "ref": 0.60302, "refErr": 0.00071, "pull": 0.95, "status": "ok", "sweeps": 250}
```

`pull` is (value − ref) / combined error. `status` is `ok`, `warming` (too little data) or `alert`.

| Name | Meaning | Unit | Alert when |
|---|---|---|---|
| `ym_plaquette` | Average plaquette, 6³ × 8, β = 2.3 | none | pull beyond 4 against the manuscript |
| `ym_twist_free_energy` | Cost of one twist, F = −log z, 4⁴ | none | pull beyond 4 against the manuscript |
| `ym_flux_probability` | Chance of one unit of flux, (1 − z)/2 | none | not judged |
| `ym_glueball_mass_t0` | Scalar glueball, first time step. Runs a little high | √σ | pull beyond 4 against our long run |
| `ym_glueball_mass_t1` | The same, second time step. Noisier, closer to the true mass | √σ | pull beyond 4 against our long run |
| `ym_flux_energy` | Energy of a flux loop around the box | 1/spacing | not judged |
| `ghost_weight_error` | Largest distance of the ghost factor from 1 | none | above 10⁻¹⁰ |
| `shadow_local_change` | Largest change the shadow makes to a plaquette | none | not 0 |
| `shadow_twisted_configs` | Hidden fields found that allow a twist | count | not 0 |

Errors allow for correlation between successive sweeps: values are averaged in bins that grow with the run. Early in a run, with few bins, they are themselves uncertain.

## Command line

```bash
node dashboard/session.js --rounds 100 --every 10 > session.jsonl   # one event per line
node dashboard/session.js --rounds 100 --prom metrics.prom          # also Prometheus text format
node dashboard/session.js --rounds 3 --break-ghost 0.1              # must raise an alert, exit code 1
```

The exit code is 1 if any check ends in `alert`. The same `--seed` gives the same session.
