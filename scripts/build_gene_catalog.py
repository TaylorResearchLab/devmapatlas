"""Build the static gene identity and community index from public sources."""
import argparse
import base64
import csv
import hashlib
import gzip
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]


def build(hgnc, docs):
    with hgnc.open(encoding="utf-8-sig", newline="") as stream:
        genes = {
            row["symbol"]: [row["hgnc_id"], row["name"], row["ensembl_gene_id"], row["entrez_id"]]
            for row in csv.DictReader(stream, delimiter="\t")
            if row["status"] == "Approved"
        }
    if len(genes) < 40000 or genes.get("JAG1", [""])[0] != "HGNC:6188":
        raise ValueError("Unexpected HGNC catalog")
    sources = []
    communities = {}
    for file in sorted(docs.glob("*-communities.html")):
        match = re.search(r'<script\b[^>]*id="cluster"[^>]*>(.*?)</script>', file.read_text(), re.S)
        if not match:
            continue
        study = json.loads(match[1])
        source = len(sources)
        sources.append([study["name"], study["study"], file.name])
        for group_id, group in study["groups"].items():
            for symbol in group["symbols"]:
                communities.setdefault(symbol, []).append([source, group_id])
    if not communities.get("JAG1"):
        raise ValueError("Expected JAG1 in published communities")
    return {"genes": genes, "communities": communities, "sources": sources,
            "hgnc_sha256": hashlib.sha256(hgnc.read_bytes()).hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("hgnc", type=Path, help="HGNC complete-set TSV")
    parser.add_argument("--docs", type=Path, default=ROOT / "docs")
    args = parser.parse_args()
    catalog = build(args.hgnc, args.docs)
    payload = json.dumps(catalog, sort_keys=True, separators=(",", ":")).encode()
    packed = base64.b64encode(gzip.compress(payload, mtime=0)).decode("ascii")
    (args.docs / "assets/gene-catalog.js").write_text(
        "window.devmapGeneCatalogGzip=" + json.dumps(packed) + ";\n", encoding="utf-8")
    print(f"{len(catalog['genes'])} approved symbols; {len(catalog['communities'])} community genes")
