#!/usr/bin/env python3
"""Intersect outward neighbor sets in the saved BIFO full_HGNC export.

Source is the export's query gene and target is its stored neighbor. These
columns do not encode biological assertion direction. Results are private
candidate nominations, not provenance-verified graph evidence.
"""
import argparse
from collections import defaultdict
import csv
import json
import os
from pathlib import Path
import sys

DEFAULT_SEEDS = ["AURKB", "CDCA5", "SKA1", "ESCO2"]
NODE_HEADER = ["node_id", "label", "name", "sab"]
EDGE_HEADER = ["source", "target", "predicate"]


def rows(path, fields):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        if next(reader, None) != fields:
            raise ValueError(f"Unexpected header in {path.name}")
        for row in reader:
            if len(row) != len(fields):
                raise ValueError(f"{path.name}: unexpected columns near line {reader.line_num}")
            yield row


def key(value):
    value = value.strip()
    return value[:-4].rstrip() if value.endswith(" CUI") else value


def intersect(nodes, edges, symbols, out):
    wanted = {name: g for g in symbols for name in (g, g + " gene")}
    hits = {g: set() for g in symbols}
    print("Resolving exact HGNC seed names...", flush=True)
    for node, _, name, sab in rows(nodes, NODE_HEADER):
        if sab.strip() == "HGNC" and name.strip() in wanted and key(node):
            hits[wanted[name.strip()]].add(key(node))
    if any(len(v) != 1 for v in hits.values()):
        raise ValueError(f"Unresolved or ambiguous HGNC seed IDs: {dict((k,sorted(v)) for k,v in hits.items())}")
    ids = {g: next(iter(v)) for g, v in hits.items()}
    by_id = {value: gene for gene,value in ids.items()}
    if len(by_id) != len(ids):
        raise ValueError("Seed names map to a shared graph node.")

    print("Scanning stored seed-to-neighbor rows...", flush=True)
    neighbors = {g: defaultdict(set) for g in symbols}
    for source, target, predicate in rows(edges, EDGE_HEADER):
        root = by_id.get(key(source))
        if root is None:
            continue
        dst = key(target)
        if dst and dst != ids[root]:
            neighbors[root][dst].add(predicate.strip())

    if any(not values for values in neighbors.values()):
        raise ValueError("A mapped seed has no outward neighbors: " +
                         ", ".join(g for g,v in neighbors.items() if not v))
    support = defaultdict(list)
    direct = []
    for gene, members in neighbors.items():
        for n, predicates in members.items():
            if n in by_id:
                direct.append((gene, by_id[n], sorted(predicates)))
            else:
                support[n].append(gene)
    candidates = {n: tuple(v) for n, v in support.items() if len(v) >= 2}
    metadata = defaultdict(set)
    if candidates:
        print("Adding labels to shared neighbor nodes...", flush=True)
        for node, label, name, sab in rows(nodes, NODE_HEADER):
            node_id = key(node)
            if node_id in candidates:
                metadata[node_id].add((sab.strip(), label.strip(), name.strip()))

    ranked = sorted(candidates, key=lambda n: (-len(candidates[n]), n))
    summary = {
        "seed_ids": ids,
        "unique_outward_neighbors_including_other_seeds": {g: len(v) for g,v in neighbors.items()},
        "direct_seed_pairs_in_stored_orientation": sorted(direct),
        "shared_non_seed_nodes": len(candidates),
        "shared_nodes_by_distinct_seed_count": {
            str(i): sum(len(v) == i for v in candidates.values()) for i in range(2, len(symbols)+1)
        },
        "scope": "Non-seed is not necessarily outside C34. Source and target are export orientation, not assertion direction. SAB is a node vocabulary, not edge provenance. Ranking is descriptive, not corrected for common hubs."
    }
    os.umask(0o077)
    out.mkdir(mode=0o700)
    with (out / "shared_neighbors.tsv").open("w", encoding="utf-8", newline="") as f, (
            out / "shared_neighbor_predicates.tsv").open("w", encoding="utf-8", newline="") as g:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        e = csv.writer(g, delimiter="\t", lineterminator="\n")
        w.writerow(["node_id","seed_count","seeds","preferred_name","node_sabs","node_labels"])
        e.writerow(["node_id","seed_symbol","seed_id","predicates_in_stored_root_neighbor_orientation"])
        for n in ranked:
            m = metadata[n]
            prefer = {"HGNC":0,"GO":1,"REACTOME":2}
            names = sorted(((prefer.get(sab, 9), name.casefold(), name)
                            for sab, _, name in m if name), key=lambda item:(item[0],item[1],item[2]))
            w.writerow([n,len(candidates[n]),";".join(candidates[n]),names[0][2] if names else "",
                        ";".join(sorted({sab for sab,_,_ in m if sab})),
                        ";".join(sorted({label for _,label,_ in m if label}))])
            for seed in candidates[n]:
                e.writerow([n,seed,ids[seed],json.dumps(sorted(neighbors[seed][n]),ensure_ascii=False)])
    result = json.dumps(summary, indent=2, ensure_ascii=False)
    (out / "summary.json").write_text(result+"\n",encoding="utf-8")
    print(result, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", required=True, type=Path)
    parser.add_argument("--edges", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path, help="New directory; existing directories are not overwritten.")
    parser.add_argument("--seeds", nargs="+", default=DEFAULT_SEEDS)
    args = parser.parse_args()
    if len(set(args.seeds)) != len(args.seeds) or len(args.seeds)<2:
        parser.error("Supply two or more distinct HGNC symbols.")
    if args.out.exists() or args.out.is_symlink():
        parser.error("Output directory already exists.")
    try:
        intersect(args.nodes,args.edges,args.seeds,args.out)
    except (OSError, ValueError, csv.Error) as e:
        sys.exit(f"DDKG shared-neighbor check failed: {e}")


if __name__ == "__main__":
    main()
