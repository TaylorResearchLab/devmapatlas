#!/usr/bin/env python3
"""Rebuild the Cranley DevMap-CHD registry enrichment asset; requires SciPy."""
import json
import re
from pathlib import Path

from scipy.stats import hypergeom

docs = Path(__file__).resolve().parents[1] / "docs"
html = (docs / "cranley-communities.html").read_text()
graph = json.loads(re.search(r'<script type="application/json" id="cluster">(.*?)</script>', html, re.S)[1])
releases = json.loads((docs / "assets/releases.js").read_text().strip()
                      .removeprefix("window.DEVMAP_RELEASES=").removesuffix(";"))
registry = {symbol for symbol, record in releases.items() if record.get("hgnc")}
universe = [symbol for g in graph["groups"].values() for symbol in g["symbols"]]
n = len(set(universe))
assert n == len(universe) == 13237 and len(registry) == 662
covered = len(registry.intersection(universe))
rows = []
for group, values in graph["groups"].items():
    hits = sorted(registry.intersection(values["symbols"]))
    size = len(values["symbols"])
    expected = size * covered / n
    row = dict(name="DevMap-CHD registry (2026.09.08)", hits=hits,
               source=len(registry), covered=covered, expected=expected,
               fold=len(hits)/expected, p=float(hypergeom.sf(len(hits)-1, n, covered, size)))
    rows.append((group, row))
rows.sort(key=lambda pair: pair[1]["p"])
q = 1.0
for index in range(len(rows)-1, -1, -1):
    row = rows[index][1]
    q = min(q, row["p"] * len(rows) / (index+1))
    row["q"] = q
result = dict(n=n, tests=len(rows), groups={group: [row] for group, row in rows})
(docs / "assets/cranley-chd.js").write_text(
    "window.DEVMAP_CRANLEY_CHD=" + json.dumps(result, separators=(",", ":")) + ";\n")
