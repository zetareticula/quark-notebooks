"""The simulation, checked against exact results, the manuscript and a second program."""

import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from quarkmean.lattice import Lattice, activity, exact_2d, ghost_weight, qmul, wilson_dirac

ROOT = Path(__file__).resolve().parents[1]
needs_node = pytest.mark.skipif(not shutil.which("node"), reason="needs Node.js")


def node(code):
    pre = "const E=require('./dashboard/engine.js');const out=(x)=>console.log(JSON.stringify(x));"
    res = subprocess.run(["node", "-e", pre + code], cwd=ROOT, capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    return json.loads(res.stdout)


def binned(x, bins=20):
    b = np.reshape(x, (bins, -1)).mean(1)
    return b.mean(), b.std(ddof=1) / np.sqrt(bins)


def numpy_plaquette(beta, size=4, n=1200, seed=3):
    lat, x = Lattice(size, beta, seed), []
    for i in range(n + 100):
        lat.sweep()
        if i >= 100:
            x.append(lat.plaquettes().mean())
    return binned(x)


def test_links_stay_unit_length():
    lat = Lattice(4, 2.3, 1)
    for _ in range(50):
        lat.sweep()
    assert np.allclose((lat.links**2).sum(1), 1, atol=1e-12)


def test_strong_coupling_expansion():
    m, e = numpy_plaquette(0.7)
    u = activity(0.7)
    assert abs(m - u - 4 * u**5) < 4 * e + 5 * u**7


def test_twist_in_two_dimensions():
    # Independent check against direct integration on a 1 x 1 torus.
    rng = np.random.default_rng(0)
    q = rng.normal(size=(2, 4, 400_000))
    q /= np.sqrt((q**2).sum(1, keepdims=True))
    a, b = q
    conj = np.array([1, -1, -1, -1])[:, None]
    p = qmul(qmul(a, b), qmul(a * conj, b * conj))[0]
    estimate = np.exp(-1.0 * p).mean() / np.exp(1.0 * p).mean()
    assert abs(estimate - exact_2d(1.0, 1)) < 0.01
    assert exact_2d(2.3, 40) > 1 - 1e-10


@pytest.mark.parametrize("size", [2, 4])
def test_ghost_cancels(size):
    lat = Lattice(size, 2.3, 5)
    for _ in range(10):
        lat.sweep()
    assert abs(ghost_weight(wilson_dirac(lat)) - 1) < 1e-10


def test_ghost_control_fails():
    assert abs(ghost_weight(wilson_dirac(Lattice(2, 2.3, 5), breaker=0.1)) - 1) > 0.01


@needs_node
@pytest.mark.parametrize("beta", [0.7, 2.3])
def test_engine_agrees_with_numpy(beta):
    m, e = numpy_plaquette(beta)
    j = node(
        f"const l=new E.Lattice({{L:4,beta:{beta},seed:9}}),r=new E.Running();"
        "for(let i=0;i<6000;i++){l.update(1);if(i>=200)r.push(l.meanPlaquette())}"
        "out([r.mean,r.err])"
    )
    assert abs(m - j[0]) < 4 * np.hypot(e, j[1])


@needs_node
@pytest.mark.parametrize(
    "beta,value,error",
    [(0.4, 0.099386, 0.000156), (1.7, 0.413763, 0.000220), (2.5, 0.652647, 0.000285)],
)
def test_engine_reproduces_manuscript_plaquettes(beta, value, error):
    m, e = node(
        f"const l=new E.Lattice({{L:6,beta:{beta},seed:21}}),r=new E.Running();"
        "for(let i=0;i<1700;i++){l.update(1);if(i>=200)r.push(l.meanPlaquette())}"
        "out([r.mean,r.err])"
    )
    assert abs(m - value) < 4 * np.hypot(e, error)


@needs_node
def test_overrelaxation_keeps_the_action():
    a, b = node(
        "const l=new E.Lattice({L:4,beta:2.3,lambda:0,seed:2,hot:true});const a=l.meanPlaquette();"
        "for(let i=0;i<20;i++)l.overrelax();out([a,l.meanPlaquette()])"
    )
    assert abs(a - b) < 1e-12


@needs_node
def test_engine_ghost_matches_numpy():
    """Same links, two independent constructions of the quark matrix."""
    r = node(
        "const l=new E.Lattice({L:2,beta:2.3,seed:4,hot:true});"
        "const g=E.ghostDeterminant(l,0.5,0.1);"
        "out({U:[...l.U],logAbs:g.logAbs,phase:g.phase})"
    )
    lat = Lattice(2, 2.3)
    lat.links = np.moveaxis(np.reshape(r["U"], (2, 2, 2, 2, 4, 4)), (4, 5), (0, 1))
    sign, log = np.linalg.slogdet(wilson_dirac(lat, breaker=0.1))
    assert np.isclose(log, r["logAbs"])
    assert np.isclose(sign, np.exp(1j * r["phase"]))


@needs_node
def test_shadow_is_locally_invisible_and_admits_no_twist():
    r = node(
        "const l=new E.Lattice({L:4,beta:2.3,seed:4,hot:true});const s=[];"
        "for(let i=0;i<50;i++)s.push(E.shadowCheck(l));out(s)"
    )
    assert all(s["maxLocal"] == 0 and s["sheetProduct"] == 1 for s in r)
    assert len({tuple(s["hol"]) for s in r}) > 8  # the hidden field really does vary


def session(*args):
    cmd = ["node", "dashboard/session.js", *args]
    res = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    return res, [json.loads(x) for x in res.stdout.splitlines()]


@needs_node
def test_twist_spine_on_a_solvable_path():
    """Gaussian Y whose tilted laws are known: F = mu - s^2 / 2 = 0.5, by all three routes."""
    r = node(
        "const r=E.makeRng(5),x=E.gaussLegendre(10).x;"
        "const g=()=>Math.sqrt(-2*Math.log(r()))*Math.cos(2*Math.PI*r());"
        "const S=new E.TwistSpine(x);"
        "x.forEach((l,j)=>{for(let i=0;i<40000;i++)S.push(j,45.5-90*l+Math.sqrt(90)*g())});"
        "out(S.results())"
    )
    for k in ("middle", "forward", "reverse"):
        assert r[k]["err"] < 0.05
        assert abs(r[k]["value"] - 0.5) < 4 * r[k]["err"], k
    assert abs(r["gap"]["value"]) < 4 * r["gap"]["err"]


@needs_node
def test_session_is_healthy_and_repeatable(tmp_path):
    prom = tmp_path / "m.prom"
    res, events = session("--rounds", "40", "--prom", str(prom))
    assert res.returncode == 0, [e for e in events if e["status"] == "alert"]
    assert [e["seq"] for e in events] == list(range(1, len(events) + 1))
    assert session("--rounds", "40")[1] == events
    for line in prom.read_text().splitlines():
        assert re.match(r"^(# TYPE \w+ gauge|\w+ -?[\d.e+-]+)$", line), line
    documented = set(re.findall(r"^\| `(\w+)`", (ROOT / "docs/METRICS.md").read_text(), re.M))
    assert {e["name"] for e in events} - {"ym_warmup_fraction"} == documented


@needs_node
def test_broken_ghost_raises_an_alert():
    res, events = session("--rounds", "2", "--only", "twist", "--break-ghost", "0.1")
    assert res.returncode == 1
    assert {e["name"] for e in events if e["status"] == "alert"} == {"ghost_weight_error"}
