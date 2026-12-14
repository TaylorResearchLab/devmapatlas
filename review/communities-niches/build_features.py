"""Index already public Cranley niche enrichment summaries for Feature Explorer."""
import json
from pathlib import Path
import re

docs = Path(__file__).resolve().parents[2] / "docs"
doc = (docs / "cranley.html").read_text()
data = json.loads(re.search(r'<script id="dataset" type="application/json">(.*?)</script>', doc, re.S)[1])
if data["id"] != "cranley" or data.get("resultsOnly") is not True:
    raise ValueError("Expected the public Cranley results-only export")
grid = []
seen = set()
for a in data["niches"]:
    age = re.fullmatch(r"(\d+) PCW", a["age"])
    if not age:
        continue  # across-age tests are not stage-specific
    key = int(age[1]), a["name"]
    if key in seen:
        raise ValueError(f"Duplicate niche-by-PCW cell: {key}")
    seen.add(key)
    hits = []
    for name, collection, overlap, available, fold, q, *_ in a["terms"]:
        if collection == "GO BP" and 0 <= q <= 1 and fold > 0 and 0 < overlap <= available:
            hits.append([name, overlap, available, fold, q])
    grid.append([*key, "No scored enrichment result" not in a["note"], hits])
assert len(grid) > 50 and any(row[3] for row in grid)
payload = json.dumps(grid, ensure_ascii=True, separators=(",", ":")).replace("<", "\\u003c")
(docs / "assets/cranley-feature-results.js").write_text("window.cranleyFeatureRows = " + payload + ";\n")
