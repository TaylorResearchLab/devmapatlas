"""Render the frozen 4-PCW C104 spot SOM, without refitting."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path

PIN = "49d57d8f949bd917ced39f4cca0d476efa0d4f177952196ae04683780c808a62"
PAPER = "https://doi.org/10.1038/s41586-026-11125-y"

def render(src, header):
    if hashlib.sha256(src.read_bytes()).hexdigest() != PIN:
        raise ValueError("Expected the pinned C104 assignment file")
    with gzip.open(src, "rt", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 413
    assert {(r["pcw"], r["donor_id"], r["sample_id"]) for r in rows} == {
        ("4", "C104", "HCAHeartST13162332")}
    counts = [Counter() for _ in range(64)]
    for r in rows:
        node = int(r["som_node"])
        if not 0 <= node < 64:
            raise ValueError("Node outside the grid")
        counts[node][r["region_label"]] += 1
    totals = [sum(c.values()) for c in counts]
    mx = max(totals)
    buttons = "".join(
        f'<button type="button" data-node="{i}" aria-pressed="false" '
        f'aria-label="Node {i}, {n} spots" style="--shade:{n/mx*.55:.3f}">{i}<small>{n}</small></button>'
        for i,n in enumerate(totals))
    points = [(float(r["spatial_x"]), float(r["spatial_y"]), int(r["som_node"])) for r in rows]
    x0, x1 = min(p[0] for p in points), max(p[0] for p in points)
    y0, y1 = min(p[1] for p in points), max(p[1] for p in points)
    span = max(x1-x0,y1-y0)
    dots = "".join(f'<circle cx="{14+332*(x-x0)/span:.2f}" cy="{14+332*(y-y0)/span:.2f}" r="3" data-node="{n}"/>' for x,y,n in points)
    data = json.dumps([dict(sorted(c.items(), key=lambda kv:(-kv[1],kv[0]))) for c in counts]).replace("<", r"\u003c")
    return f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>C104 spatial SOM | DevMap</title>
<link rel="stylesheet" href="./assets/communities.css">
<link rel="stylesheet" href="./assets/site-header.css">
<link rel="stylesheet" href="./assets/gene-profile.css?v=2">
<style>

h1{{line-height:1.15}}a{{color:#155f61}}.layout{{display:grid;grid-template-columns:1fr 1fr;gap:24px}}.grid{{display:grid;grid-template-columns:repeat(8,minmax(0,1fr));gap:3px}}button{{font:inherit;cursor:pointer}}.grid button{{background:rgba(39,145,136,var(--shade));border:1px solid #aab7b3;color:#182d3b;min-height:44px;padding:0}}small{{display:block;font-size:.73em}}.grid button[aria-pressed=true]{{outline:2px solid #5e2c83;outline-offset:-2px;background:#e5d4f5}}svg{{max-width:100%;max-height:420px;display:block;border:1px solid #aab7b3}}circle{{fill:#aebdbb}}circle.active{{fill:#5e2c83}}#detail{{min-height:1.5em}}@media(max-width:680px){{.layout{{grid-template-columns:1fr}}}}
.profile .grid button.som-merged-tile{{background:var(--group-color);border:2px solid #405963}}.som-group-id{{display:block;font-size:.69em;font-weight:700}}
</style>
<body>{header}
<main class="wrap profile">
<section class="gene-panel">
<p class="eyebrow">DevMap / Communities / Spatial SOM</p>
<aside class="citation"><strong>Source atlas:</strong> <a href="{PAPER}">Cranley et al. (2026)</a></aside>
<h1>Cardiac spatial SOM</h1>
<p><strong>C104 · 4 PCW</strong></p>
<p>This 8 × 8 self-organizing map groups 413 tissue spots from one heart section by expression profile. The grid shows the original DevMap SOM assignments. The tissue view shows the corresponding spot positions.</p>
<nav class="gene-links" aria-label="Heart community views"><a href="./communities.html#som">Communities</a><a href="./cranley-communities.html">Leiden / gene UMAP</a></nav>
</section>
<div class="layout">
<section class="gene-panel"><h2>SOM grid</h2><label for="som-view">Map view </label><select id="som-view"><option value="original">Original 8 × 8</option><option value="grouped">Grouped (ACC)</option></select><p id="som-group-note" hidden role="status"></p><p id="som-enrichment-jump"><a href="#som-enrichment">Scroll down for enrichment results</a></p><p>Each tile shows a node ID and its spot count. Select a node to see its spots and atlas anatomy labels.</p><div class="grid">{buttons}</div></section>
<section class="gene-panel"><h2>Tissue coordinates</h2><svg viewBox="0 0 360 360" role="img" aria-label="C104 spots; selected SOM node highlighted in purple">{dots}</svg><p id="detail" aria-live="polite">Select a node.</p></section>
</div>
<section class="gene-panel" id="som-enrichment" aria-labelledby="som-enrichment-title">
<h2 id="som-enrichment-title">SOM pathway enrichment</h2>
<p>Reactome gene-set enrichment (GSEA) uses the archived expression rankings for nodes 0, 1 and 2 in this section. Positive NES favors the selected node; negative NES favors its comparison group. Bold q values mark FDR q &lt; 0.05.</p>
<p class="muted">The comparable-spots analysis uses spots with overlapping library depth and feature detection within shared coordinate groups. The full analysis uses all spots in those shared coordinate groups.</p>
<div id="som-enrichment-controls" class="tools"></div>
<div id="som-enrichment-results" aria-live="polite"><p>Select SOM node 0, 1 or 2 to see its pathway results.</p></div>
</section></main>
<script>
const counts={data};let selected=null;
const buttons=[...document.querySelectorAll('button[data-node]')];
const dots=[...document.querySelectorAll('circle[data-node]')];
for(const button of buttons)button.addEventListener('click',()=>{{
  selected=button.dataset.node;
  for(const b of buttons)b.setAttribute('aria-pressed',String(b===button));
  for(const dot of dots){{
    const active=dot.dataset.node===selected;dot.classList.toggle('active',active);
    if(active)dot.parentNode.append(dot);
  }}
  const labels=Object.entries(counts[Number(selected)]);
  const n=labels.reduce((s,[,v])=>s+v,0);
  document.querySelector('#detail').textContent=n?('Node '+selected+' · '+n+' spots · '+labels.map(([l,v])=>l+': '+v).join('; ')):('Node '+selected+' · no assigned spots');
}});
</script><script src="./assets/c104-som-enrichment.js?v=2" defer></script><script src="./assets/c104-som-acc-view.js" defer></script></body></html>
"""

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("assignments", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--communities", type=Path, default=Path("docs/communities.html"))
    args = p.parse_args()
    layout = args.communities.read_text(encoding="utf-8")
    header = layout[layout.index("<header "):layout.index("</header>")+len("</header>")]
    args.output.write_text(render(args.assignments, header), encoding="utf-8")
