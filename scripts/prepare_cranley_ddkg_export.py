#!/usr/bin/env python3
"""Compile a read-only DDKG Cypher export from a pinned Cranley gene graph."""
import argparse
import csv
import json
import re
from pathlib import Path

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("atlas_html", type=Path)
p.add_argument("--cluster", default="34", help="Leiden ID or 'all' (default: 34)")
p.add_argument("--target-sabs", default="HGNC,GO,REACTOME",
               help="Comma-separated target Code.SAB values")
p.add_argument("--out", type=Path, required=True)
a = p.parse_args()
html = a.atlas_html.read_text(encoding="utf-8")
m = re.search(r'<script[^>]+id="cluster"[^>]*>(.*?)</script>', html, re.S)
if not m:
    p.error("Could not find the embedded Cranley cluster JSON")
d = json.loads(m[1])
if not d["study"].startswith("Cranley"):
    p.error("Expected the Cranley communities snapshot")
graph = d["groups"]
if a.cluster != "all" and a.cluster not in graph:
    p.error("Unknown community")
seeds = sorted((s, k) for k, g in graph.items()
               if a.cluster == "all" or k == a.cluster for s in g["symbols"])
if not seeds or len({s for s, _ in seeds}) != len(seeds):
    p.error("Empty or duplicate seeds")
sabs = sorted({s.strip() for s in a.target_sabs.split(",") if s.strip()})
if not sabs or any(not re.fullmatch(r"[A-Za-z0-9_.-]+", s) for s in sabs):
    p.error("Expected valid Code.SAB values")
a.out.mkdir(parents=True, exist_ok=True)
with (a.out / "seeds.tsv").open("w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["atlas_symbol", "community"])
    w.writerows(seeds)

# Inline generated data (not executable input) avoids server-side file imports.
base = "UNWIND " + json.dumps([dict(symbol=s, community=k) for s, k in seeds]) + " AS input\n"
# JSON quotes around object keys must be replaced with Cypher map keys.
# Only fixed field names at the start of a map or after its comma are changed.
base = re.sub(r'([{,]\s*)"(symbol|community)"\s*:', r'\1\2:', base)
base += """OPTIONAL MATCH (t:Term {name: input.symbol})-[:PT]-(gcode:Code {SAB:'HGNC'})-[:CODE]-(gene:Concept)
WHERE gene.CUI IS NOT NULL
WITH input, collect(DISTINCT [gcode.CODE, gene.CUI]) AS candidates
"""
mapping = """RETURN input.symbol AS atlas_symbol, input.community AS community,
       size(candidates) AS n_hgnc_concept_matches, candidates AS hgnc_code_cui_pairs
ORDER BY atlas_symbol;
"""
edges = """WHERE size(candidates) = 1
WITH input, candidates[0] AS hit
MATCH (gene:Concept {CUI: hit[1]})
MATCH (gene)-[r]-(neighbor:Concept)-[:CODE]-(code:Code)
WHERE neighbor <> gene AND neighbor.CUI IS NOT NULL
  AND code.SAB IN TARGET_SABS
RETURN DISTINCT input.symbol AS atlas_symbol, input.community AS community,
       hit[0] AS seed_hgnc_code, gene.CUI AS seed_cui,
       startNode(r).CUI AS subject_cui, type(r) AS predicate,
       endNode(r).CUI AS object_cui, coalesce(r.SAB, '') AS edge_sab,
       toString(coalesce(r.evidence_id, r.pmid, '')) AS evidence_ref,
       neighbor.CUI AS neighbor_cui, code.SAB AS neighbor_sab, code.CODE AS neighbor_code;
""".replace("TARGET_SABS", json.dumps(sabs))
frontier = """WHERE size(candidates) = 1
WITH DISTINCT candidates[0][1] AS seed_cui
MATCH (gene:Concept {CUI: seed_cui})-[]-(bridge:Concept)-[:CODE]-(bridge_code:Code)
WHERE bridge <> gene AND bridge.CUI IS NOT NULL
  AND bridge_code.SAB IN TARGET_SABS
WITH bridge, collect(DISTINCT bridge_code.SAB) AS bridge_sabs
MATCH (bridge)-[r]-(neighbor:Concept)-[:CODE]-(code:Code)
WHERE bridge <> neighbor AND neighbor.CUI IS NOT NULL
  AND (code.SAB = 'HGNC' OR ('HGNC' IN bridge_sabs AND code.SAB IN TARGET_SABS))
RETURN DISTINCT bridge.CUI AS bridge_cui,
       startNode(r).CUI AS subject_cui, type(r) AS predicate,
       endNode(r).CUI AS object_cui, coalesce(r.SAB, '') AS edge_sab,
       toString(coalesce(r.evidence_id, r.pmid, '')) AS evidence_ref,
       neighbor.CUI AS neighbor_cui, code.SAB AS neighbor_sab, code.CODE AS neighbor_code;
""".replace("TARGET_SABS", json.dumps(sabs))
(a.out / "seed-mapping.cypher").write_text(base + mapping, encoding="utf-8")
(a.out / "one-hop.cypher").write_text(base + edges, encoding="utf-8")
(a.out / "second-hop.cypher").write_text(base + frontier, encoding="utf-8")
print(f"{len(seeds)} seed symbols; target Code.SAB: {', '.join(sabs)}")
