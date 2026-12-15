#!/usr/bin/env python3
"""Pilot seed-gene to protein to endpoint paths on the saved full_HGNC CSVs.

Requires a distinct first-hop protein candidate, not a same-ID alias.
Source and target here are export orientation, not biological direction.
"""
import argparse
from collections import Counter, defaultdict
import csv
import json
import os
from pathlib import Path
import sys

from ddkg_shared_neighbors import DEFAULT_SEEDS, EDGE_HEADER, NODE_HEADER, key, rows

PROTEIN_SABS = {
    "UNIPROT", "UNIPROTKB", "SWISSPROT", "SWISSPROT_TREMBL", "TREMBL",
    "PRO", "PR", "PROTEIN_ONTOLOGY", "PRO_ONTOLOGY", "REFSEQ_PROTEIN",
}
PROTEIN_LABELS = {"protein", "polypeptide", "gene product", "gene_product"}


def metadata(path, wanted):
    result = defaultdict(set)
    for node, label, name, sab in rows(path, NODE_HEADER):
        node_id = key(node)
        if node_id in wanted:
            result[node_id].add((sab.strip().upper(), label.strip(), name.strip()))
    return result


def is_protein(node_meta):
    return any(sab in PROTEIN_SABS or label.replace("biolink:", "").strip().lower()
               in PROTEIN_LABELS for sab, label, _ in node_meta)


def labels(meta):
    return ";".join(sorted({sab for sab, _, _ in meta if sab})) or "UNKNOWN"


def name(meta):
    return next((v[2] for v in sorted(meta, key=lambda x: (x[0] not in PROTEIN_SABS, x[2].casefold(), x)) if v[2]), "")


def group(meta):
    sabs = {sab for sab, _, _ in meta}
    if "MSIGDB" in sabs:
        return "MSIGDB"
    if sabs.intersection({"GO", "REACTOME", "CORUM", "COMPLEXPORTAL", "COMPLEX_PORTAL", "WIKIPATHWAYS"}):
        return "GO_PATHWAY_OR_COMPLEX_VOCAB"
    if "HGNC" in sabs:
        return "HGNC"
    if is_protein(meta):
        return "PROTEIN_VOCAB_OR_LABEL"
    return "OTHER_LABELED" if sabs else "UNKNOWN"


def run(args):
    lookup = {label: g for g in args.seeds for label in (g,g+" gene")}
    hits = defaultdict(set)
    print("Resolving exact HGNC seed names...",flush=True)
    for node, _, text, sab in rows(args.nodes,NODE_HEADER):
        if sab.strip().upper()=="HGNC" and text.strip() in lookup and key(node):
            hits[lookup[text.strip()]].add(key(node))
    if any(len(hits[g]) != 1 for g in args.seeds):
        raise ValueError("Missing or ambiguous HGNC seed mapping: " +
                         ", ".join(g for g in args.seeds if len(hits[g])!=1))
    seeds = {next(iter(hits[g])):g for g in args.seeds}
    if len(seeds)!=len(args.seeds):
        raise ValueError("Multiple seeds map to the same node.")
    hop1 = defaultdict(lambda: defaultdict(set))
    print("Scanning first-hop rows from the gene roots...",flush=True)
    for source,target,predicate in rows(args.edges,EDGE_HEADER):
        s,t = key(source),key(target)
        if s in seeds and t and t!=s:
            hop1[t][s].add(predicate.strip())
    first_meta = metadata(args.nodes,hop1.keys() | seeds.keys())
    prototypes = {n for n in hop1 if n not in seeds and is_protein(first_meta[n])
                  and "MSIGDB" not in {v[0] for v in first_meta[n]}}
    vocabulary = Counter()
    for node in hop1:
        for sab in {s for s, _, _ in first_meta[node] if s} or {"UNKNOWN"}:
            vocabulary[sab] += 1

    outgoing = defaultdict(lambda: defaultdict(set))
    incoming = defaultdict(lambda: defaultdict(set))
    capped = {"outbound":set(), "inbound":set()}
    def add(store, how, protein, endpoint, predicate):
        if endpoint in seeds or not endpoint or endpoint==protein or protein in capped[how]:
            return
        stash=store[protein]
        if endpoint not in stash and len(stash)>=args.degree_cap:
            capped[how].add(protein)
            stash.clear()
            return
        stash[endpoint].add(predicate.strip())

    if prototypes:
        print("Scanning rows touching the distinct protein candidates...",flush=True)
        for source,target,predicate in rows(args.edges,EDGE_HEADER):
            s,t = key(source),key(target)
            if s in prototypes:
                add(outgoing,"outbound",s,t,predicate)
            if t in prototypes:
                add(incoming,"inbound",t,s,predicate)

    endpoints = set().union(*(m.keys() for m in list(outgoing.values()) + list(incoming.values())))
    other = metadata(args.nodes,endpoints - first_meta.keys()) if endpoints - first_meta.keys() else {}
    def meta(node):
        return first_meta.get(node) or other.get(node) or set()
    endpoint_support = defaultdict(lambda: defaultdict(set))
    pathways = {}
    os.umask(0o077)
    args.out.mkdir(mode=0o700)
    with (args.out/"first_hop_vocab.tsv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["node_sab","distinct_first_hop_nodes"])
        w.writerows(sorted(vocabulary.items()))
    with (args.out/"protein_mediated_paths.tsv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["seed","seed_id","protein_candidate_id","protein_candidate_name","protein_candidate_sabs",
                    "first_predicates","second_export_orientation","endpoint_id","endpoint_name",
                    "endpoint_sabs","endpoint_group","second_predicates"])
        for orientation, network in (("outbound",outgoing),("inbound",incoming)):
            paths=0
            for protein, neighbors in sorted(network.items()):
                for endpoint, second_predicates in sorted(neighbors.items()):
                    g=group(meta(endpoint))
                    for seed, first_predicates in sorted(hop1[protein].items()):
                        endpoint_support[orientation][endpoint].add(seed)
                        paths+=1
                        w.writerow([seeds[seed],seed,protein,name(meta(protein)),labels(meta(protein)),
                            json.dumps(sorted(first_predicates)),orientation,endpoint,name(meta(endpoint)),
                            labels(meta(endpoint)),g,json.dumps(sorted(second_predicates))])
            pathways[orientation] = {
                "interpretable_as": "protein-to-endpoint in stored column order" if orientation=="outbound"
                    else "other graph roots sharing a protein target; not protein-to-function",
                "protein_candidates_with_paths":sum(bool(n) for n in network.values()),
                "capped_protein_candidates":len(capped[orientation]),
                "path_rows":paths,
                "endpoint_groups":dict(Counter(group(meta(n)) for n in endpoint_support[orientation])),
                "endpoint_groups_supported_by_two_or_more_seeds":
                    dict(Counter(group(meta(n)) for n, observed in endpoint_support[orientation].items() if len(observed)>1))
            }
    summary = {
        "seeds":list(seeds.values()),
        "distinct_first_hop_nodes":len(hop1),
        "protein_candidate_nodes":len(prototypes),
        "seeds_with_distinct_protein_candidates": sorted({seeds[s] for n in prototypes for s in hop1[n]}),
        "seeds_with_same_id_protein_annotation_not_counted_as_hops":sorted(seeds[s] for s in seeds if is_protein(first_meta[s])),
        "paths":pathways,
        "limits":"This is a gene-rooted export, not the complete DDKG. Protein markers mark candidates, not a proven encoding edge. Inspect both predicates, source assertions and release before interpretation. A node SAB is not edge provenance. Endpoints do not include the seed nodes. No hub-matched null is applied in this coverage pilot."
    }
    result=json.dumps(summary,indent=2)
    (args.out/"summary.json").write_text(result+"\n",encoding="utf-8")
    print(result,flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("nodes","edges","out"):
        p.add_argument("--"+key,required=True,type=Path)
    p.add_argument("--seeds",nargs="+",default=DEFAULT_SEEDS)
    p.add_argument("--degree-cap",type=int,default=5000,help="Skip a protein/orientation entirely if it exceeds this number of endpoints.")
    args=p.parse_args()
    if args.degree_cap<1 or len(set(args.seeds))!=len(args.seeds):
        p.error("Supply unique seed symbols and a positive degree cap.")
    if args.out.exists() or args.out.is_symlink():
        p.error("Output directory already exists.")
    try:
        run(args)
    except (OSError, ValueError, csv.Error) as e:
        sys.exit(f"DDKG protein path pilot failed: {e}")


if __name__=="__main__":
    main()
