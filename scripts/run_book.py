"""Execute every chapter from scratch. Fails if any cell raises.

--check     also require the text output to match what is committed
--html DIR  write HTML pages to DIR (needs nbconvert)
"""

import argparse
import copy
import sys
from pathlib import Path

import nbformat
from nbclient import NotebookClient

BOOK = Path(__file__).resolve().parents[1] / "book"


def text(nb):
    return [
        "".join(o.get("text", "") for o in c.get("outputs", []) if o.output_type == "stream")
        for c in nb.cells
        if c.cell_type == "code"
    ]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--html", type=Path)
    a = ap.parse_args()
    bad = 0
    for path in sorted(BOOK.glob("*.ipynb")):
        nb = nbformat.read(path, as_version=4)
        old = copy.deepcopy(nb)
        NotebookClient(nb, timeout=300, resources={"metadata": {"path": str(BOOK)}}).execute()
        same = text(nb) == text(old)
        bad += a.check and not same
        print(f"{path.name}: ran{'' if same else ', text output differs from the committed copy'}")
        if a.html:
            from nbconvert import HTMLExporter

            a.html.mkdir(parents=True, exist_ok=True)
            (a.html / f"{path.stem}.html").write_text(HTMLExporter().from_notebook_node(nb)[0])
    return int(bad > 0)


if __name__ == "__main__":
    sys.exit(main())
