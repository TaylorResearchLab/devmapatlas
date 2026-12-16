"""Private review panel from the frozen Cranley resolution-6 community sweep."""
import argparse
import base64
import csv
import gzip
import hashlib
import html
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean

import fitz

PDF_SHA = "6a45429e8ae41a4bb6aaa843563c82f0e9e6a01567558281abf7f5b8ad9f9aac"
AGES = (4, 5, 7, 13, 16)
esc = html.escape


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sweep", required=True, type=Path)
    p.add_argument("--communities-page", required=True, type=Path)
    p.add_argument("--community", required=True, type=int, choices=range(136), metavar="ID")
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    i, d = args.community, args.sweep
    pdf = d / "community_composites_r6.pdf"
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("Composite PDF differs from the frozen resolution-6 plate")
    before, start, after = args.communities_page.read_text().partition('id="cluster">')
    if not start:
        raise ValueError("Cannot find DevMap community data")
    groups = json.loads(after.split("</script>", 1)[0])["groups"]
    roster = [r for r in read(d / "community_gene_membership.tsv") if int(r["leiden_6"]) == i]
    if sorted(r["gene"] for r in roster) != sorted(groups[str(i)]["symbols"]):
        raise ValueError("Map roster does not match the site community")
    covered = sum(r["in_composite"] == "True" for r in roster)
    idx = [r for r in read(d / "community_panel_index.tsv")
           if r["resolution"] == "6" and int(r["community"]) == i]
    if [int(r["pcw"]) for r in idx] != list(AGES) or any(int(r["shared_features"]) != covered for r in idx):
        raise ValueError("Map index does not match the community")
    with fitz.open(pdf) as doc:
        page = doc[1 + i // 6]
        if f"C{i}" not in page.get_text().splitlines():
            raise ValueError("Community is missing on the expected plate")
        w, h = page.rect.width, page.rect.height
        y = .758 - (i % 6) * .121
        clip = fitz.Rect(.148*w, (1-y-.113)*h, .953*w, (1-y)*h)
        image = base64.b64encode(page.get_pixmap(matrix=fitz.Matrix(2, 2), clip=clip).tobytes("png")).decode()
    by_age = defaultdict(list)
    by_niche = defaultdict(list)
    for r in read(d / "community_spot_scores_r6.tsv.gz"):
        age = int(r["pcw"])
        score = float(r[f"C{i}"])
        by_age[age].append((r["sample_id"], score))
        by_niche[age, r["atlas_niche"]].append(score)
    stat = {}
    for r in idx:
        age = int(r["pcw"])
        values = by_age[age]
        if {v[0] for v in values} != {r["sample_id"]} or len(values) != int(r["spots"]):
            raise ValueError("Spot table differs from the map index")
        total = sum(v[1] for v in values)
        for (a, niche), vals in by_niche.items():
            if a != age:
                continue
            n, rest = len(vals), len(values) - len(vals)
            stat[niche, age] = (mean(vals) - (total - sum(vals))/rest if min(n, rest) >= 10 else None, n)
    rows = []
    for niche in sorted({k[0] for k in stat}):
        cells = []
        for age in AGES:
            score, n = stat.get((niche, age), (None, None))
            label = "Not sampled" if n is None else f"Not scored ({n})" if score is None else f"{score:+.3f} ({n})"
            cells.append(f"<td>{label}</td>")
        rows.append(f"<tr><th scope='row'>{esc(niche)}</th>{''.join(cells)}</tr>")
    ages = "".join(f"<th scope='col'>{v}</th>" for v in AGES)
    age_labels = "".join(f"<span>{a} PCW{' (FFPE)' if a == 16 else ''}</span>" for a in AGES)
    sections = "; ".join(f"{r['pcw']} PCW: {esc(r['sample_id'])}" for r in idx)
    args.out.write_text(f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Community {i} on tissue | DevMap review</title>
<style>
body{{margin:2rem auto;padding:0 1rem;max-width:65rem;color:#152b3a;background:#fbfcfc;font:16px/1.5 system-ui}}
h1,h2{{font-family:Georgia,serif}}section{{padding:1rem 1.5rem;background:white;border:1px solid #d1dfe3}}
img{{display:block;width:100%;height:auto}}figure{{margin:0}}.ages{{display:grid;grid-template-columns:repeat(5,1fr);text-align:center}}
.scroll{{overflow:auto}}table{{border-collapse:collapse;width:100%;white-space:nowrap}}th,td{{padding:.35rem .6rem;border-bottom:1px solid #e1eaee;text-align:left}}td{{font-variant-numeric:tabular-nums}}
small,figcaption{{color:#445c6b}}a{{color:#046363}}
</style><main>
<small>DEVMAP / CRANLEY GENE COMMUNITIES / REVIEW</small>
<h1>Community {i} on tissue</h1><p>Leiden resolution 6 · {covered} of {len(roster)} member genes contribute to the composite.</p>
<aside><strong>Citation:</strong> <a href="https://doi.org/10.1038/s41586-026-11125-y">Cranley et al. 2026. Dynamics of human cardiogenesis and its disruption in trisomy 21.</a></aside>
<section><h2>Tissue maps</h2>
<figure><div class="ages">{age_labels}</div>
<img src="data:image/png;base64,{image}" alt="Five Cranley tissue sections colored by community {i} composite expression">
<figcaption>Mean centered within-image expression rank. Shared scale: −0.692 <span style="color:#2351ae">●</span> to 0 to +0.692 <span style="color:#b23537">●</span>. {sections}.</figcaption></figure>
<h2>Niche-by-age summary</h2>
<p>Mean composite score inside each niche minus the mean in the rest of the same section. Positive values indicate higher scores inside the niche. Parentheses show the number of spots in the niche. Each comparison requires at least ten spots inside and ten outside.</p>
<div class="scroll" tabindex="0"><table><thead><tr><th rowspan="2" scope="col">Niche</th>
<th colspan="5" scope="colgroup">PCW</th></tr><tr>{ages}</tr></thead><tbody>{''.join(rows)}</tbody></table></div>
<p><small>The saved community maps cover five representative sections. The 20 PCW left-ventricle image appears in the six-age individual-gene series.</small></p>
</section></main></html>""", encoding="utf-8")


if __name__ == "__main__":
    main()
