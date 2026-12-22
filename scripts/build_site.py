"""Assemble the dashboard and the book into build/site.

--record  also rebuild dashboard/recorded.js from data/runs and the CMS fits
"""

import argparse
import html
import json
import re
import shutil
from pathlib import Path

import nbformat

ROOT = Path(__file__).resolve().parents[1]
BLURBS = {
    "01_the_question": "What confinement and the mass gap are, and a first simulation.",
    "02_flux_and_polymers": "The twist, the polymer expansion, and where proofs stop.",
    "03_the_glueball": "How to weigh a particle made only of force.",
    "04_ghost_and_shadow": "Why neither can change the glueball, and what the shadow teaches.",
    "05_cern_to_glueball": "CMS collisions, a string tension, and two CERN candidates.",
    "06_reading_the_live_session": "Events, pulls and alerts, replayed step by step.",
    "a1_reading_cms_data": "Turning two muons into a mass.",
    "a2_weighing_charm": "Why a plain average fails, and what to do instead.",
    "a3_weighing_bottom": "Using charm to calibrate the detector.",
    "a4_exotic_baryons": "Five pentaquarks, and one that was not there.",
    "a5_the_top_quark": "Two official averages, repeated, and a quark too quick for the string.",
}


def title(nb):
    return nb.cells[0].source.splitlines()[0].lstrip("# ")


def record():
    from quarkmean import weighted_mean
    from quarkmean.cornell import CANDIDATES, cern_bridge
    from quarkmean.exotics import CLAIM_1862, SEARCH_E690
    from quarkmean.top import PDG_2020, PDG_2026, QUOTED, decay_shares, lifetime, string_time

    def run(name, key):
        return json.loads((ROOT / "data/runs" / f"{name}.json").read_text())[key]

    def twist(name):
        r = run(name, "twist")
        return {**r, "F": [r["log"]["middle"]["value"], r["log"]["middle"]["err"]]}

    def pool(a, b):
        """Mean of two independent runs of equal length; the steps shown are those of the first."""
        log = {
            k: {
                "value": (a["log"][k]["value"] + b["log"][k]["value"]) / 2,
                "err": (a["log"][k]["err"] ** 2 + b["log"][k]["err"] ** 2) ** 0.5 / 2,
            }
            for k in a["log"]
        }
        return {**a, "log": log, "F": [log["middle"]["value"], log["middle"]["err"]]}

    cern = cern_bridge()
    means = {k: weighted_mean(v) for k, v in CANDIDATES.items()}
    cern["candidates"] = {k: (m.mean, m.error) for k, m in means.items()}
    chapters = [
        {"id": p, "title": title(nbformat.read(ROOT / "book" / f"{p}.ipynb", 4)), "blurb": b}
        for p, b in BLURBS.items()
    ]
    root = cern["sqrt_sigma_MeV"][0] / 1000
    top = {
        "sets": {
            y: {"quoted": QUOTED[y], "rows": [[m.label, m.value, m.up, m.dn] for m in ms]}
            for y, ms in ((2026, PDG_2026), (2020, PDG_2020))
        },
        "lifetime": lifetime(QUOTED[2026][0]),
        "string": string_time(root),
        "shares": decay_shares(),
    }
    data = {
        "top": top,
        "claim": {**CLAIM_1862, "search": SEARCH_E690},
        "glueLive": run("glue6", "glue"),
        "glueLarge": run("glue8", "glue"),
        "twist4": pool(twist("twist4_a"), twist("twist4_b")),
        "twist6": twist("twist6"),
        "cern": cern,
        "book": chapters,
    }
    (ROOT / "dashboard/recorded.js").write_text(
        "/* Written by scripts/build_site.py --record. Do not edit. */\n"
        f'"use strict";\nvar RECORDED = {json.dumps(data, indent=1)};\n'
        'if (typeof module !== "undefined") module.exports = { RECORDED };\n'
    )


def chapter(path):
    from nbconvert.filters import markdown2html

    out = []
    for c in nbformat.read(path, 4).cells:
        if c.cell_type == "markdown":
            page = markdown2html(c.source)
            out.append(re.sub(r'<a class="anchor-link".*?</a>', "", page))
            continue
        out.append(
            f"<details><summary>Show the code</summary><pre>{html.escape(c.source)}</pre></details>"
        )
        for o in c.outputs:
            if o.output_type == "stream":
                out.append(f'<pre class="out">{html.escape(o.text)}</pre>')
            elif "image/png" in o.get("data", {}):
                png = o.data["image/png"].replace("\n", "")
                out.append(
                    f'<p><img alt="Chart from this chapter" src="data:image/png;base64,{png}"></p>'
                )
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    if ap.parse_args().record:
        record()
    site = ROOT / "build/site"
    shutil.rmtree(site, ignore_errors=True)
    shutil.copytree(ROOT / "dashboard", site)
    (site / "book").mkdir()
    for p in BLURBS:
        (site / "book" / f"{p}.html").write_text(chapter(ROOT / "book" / f"{p}.ipynb"))
    print(site, sorted(f.name for f in site.rglob("*") if f.is_file()))


if __name__ == "__main__":
    main()
