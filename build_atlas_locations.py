#!/usr/bin/env python3
"""Build a deterministic static index of release-approved atlas observations."""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from urllib.parse import urlsplit

META = ("dataset_id", "atlas", "source_release", "source_url", "license_url",
        "species", "assay", "analysis_release", "method_url", "publication")
COLS = ("gene_id", "source_symbol", "tissue", "tissue_id", "stage_label",
        "native_region", "region_id", "scope", "source_section", "status",
        "metric", "value")
STATES = {"scored", "detected", "not_detected", "not_scored", "not_assayed"}
SLUG = re.compile(r"[a-z0-9]+(?:[-_.][a-z0-9]+)*")
GENE = re.compile(r"(?:HGNC:[1-9][0-9]*|ENSG[0-9]{11})")
TERM = re.compile(r"(?:UBERON|CL|FMA):[0-9]+")

def safe_url(s: str) -> bool:
    try:
        parsed = urlsplit(s)
        return (parsed.scheme == "https" and bool(parsed.hostname)
                and not parsed.username and not parsed.password and not parsed.query)
    except ValueError:
        return False

def load_dataset(root: Path):
    meta = json.loads((root / "dataset.json").read_text())
    def require(ok, why):
        if not ok:
            raise ValueError(f"{root.name}: {why}")
    require(isinstance(meta, dict) and set(meta) == set(META), "invalid manifest fields")
    require(all(isinstance(meta[k], str) and meta[k].strip() == meta[k] and meta[k]
                for k in META), "manifest values must be nonempty strings")
    require(SLUG.fullmatch(meta["dataset_id"]), "invalid dataset_id")
    require(meta["publication"] == "approved", "dataset has not been marked approved for public release")
    require(meta["species"] == "NCBITaxon:9606", "this schema currently accepts human data only")
    require(all(safe_url(meta[key]) for key in ("source_url", "license_url", "method_url")),
            "expected public HTTPS source, license and method links without credentials or query strings")
    with (root / "observations.tsv").open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(tuple(reader.fieldnames or ()) == COLS, "unexpected observation columns")
        rows, keys = [], set()
        for line, row in enumerate(reader, 2):
            require(None not in row and all(isinstance(x, str) and x.strip() == x for x in row.values()),
                    f"line {line}: missing or malformed columns")
            require(GENE.fullmatch(row["gene_id"]), f"line {line}: missing stable human gene ID")
            require(all(row[k] for k in ("source_symbol", "tissue", "stage_label", "scope")),
                    f"line {line}: missing source symbol, tissue, stage or scope")
            require(all(not row[k] or TERM.fullmatch(row[k]) for k in ("tissue_id", "region_id")),
                    f"line {line}: invalid anatomy or Cell Ontology identifier")
            require(row["status"] in STATES, f"line {line}: unknown measurement status")
            require(not row["region_id"] or row["native_region"], f"line {line}: region ID has no source label")
            value = None
            if row["status"] == "scored":
                require(row["metric"] and row["value"], f"line {line}: scored row needs metric and value")
                try:
                    value = float(row["value"])
                except ValueError:
                    require(False, f"line {line}: score is not numeric")
                require(math.isfinite(value), f"line {line}: score is not finite")
                if row["metric"] in {"rank_biserial", "spearman_rho"}:
                    require(-1 <= value <= 1, f"line {line}: score outside [-1, 1]")
            else:
                require(not row["metric"] and not row["value"],
                        f"line {line}: a nonscored row cannot have a score")
            key = tuple(row[k] for k in ("gene_id", "tissue", "stage_label",
                        "native_region", "scope", "source_section", "metric"))
            require(key not in keys, f"line {line}: duplicate observation")
            keys.add(key)
            rows.append({**row, "value": value, "dataset_id": meta["dataset_id"]})
    require(rows, "dataset has no observations")
    return meta, rows

def build(roots: list[Path]) -> dict:
    datasets, genes = {}, defaultdict(list)
    for root in roots:
        meta, rows = load_dataset(root)
        ds = meta["dataset_id"]
        if ds in datasets:
            raise ValueError(f"{ds}: duplicate dataset; only one version of a dataset may be active")
        datasets[ds] = meta
        for row in rows:
            genes[row["gene_id"]].append(row)
    def order(r):
        return tuple(r[k] for k in ("dataset_id", "tissue", "stage_label",
                    "native_region", "scope", "source_section", "metric", "status"))
    return {"schema_version": 1, "datasets": datasets,
            "genes": {gene: sorted(rows, key=order) for gene, rows in genes.items()}}

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dataset", type=Path, action="append", required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    try:
        index = build(args.dataset)
    except (ValueError, OSError) as e:
        p.error(str(e))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.out.with_name(args.out.name + ".tmp")
    tmp.write_text(json.dumps(index, ensure_ascii=False, separators=(",", ":"), sort_keys=True,
                              allow_nan=False) + "\n")
    tmp.replace(args.out)
    print(f"ATLAS_LOCATIONS_PASS {len(index['datasets'])} datasets; {len(index['genes'])} genes")

if __name__ == "__main__":
    main()
