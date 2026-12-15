#!/usr/bin/env python3
"""Sweep one-sided hypergeometric overrepresentation across atlas Leiden groups."""
import argparse
import csv
import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import false_discovery_control, hypergeom


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def upper_p(k, N, K, n):
    # Test all cluster/term pairs. Zero-hit pairs enter BH with p=1.
    Nb, Kb, nb = np.broadcast_arrays(N, K, n, k)[0:3]
    p = np.ones(k.shape, dtype=float)
    ok = k > 0
    p[ok] = hypergeom.sf(k[ok]-1, Nb[ok], Kb[ok], nb[ok])
    if not np.isfinite(p).all():
        raise ValueError("Invalid hypergeometric result")
    return p


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--membership", type=Path)
    parser.add_argument("--gmt", nargs=2, action="append", metavar=("COLLECTION", "FILE"))
    parser.add_argument("--out", type=Path)
    parser.add_argument("--resolution", choices=("2","6"), default="6")
    parser.add_argument("--self-test", action="store_true")
    a=parser.parse_args()
    if a.self_test:
        p = upper_p(np.array([[2,0],[1,1]]), 10, np.array([[3,2]]), np.array([[2],[2]]))
        np.testing.assert_allclose(p[0],[3/45,1])
        assert false_discovery_control(p.ravel())[0] >= p[0,0]
        print("ATLAS_HYPERGEOMETRIC_SELF_TEST_PASS")
        return
    if not (a.membership and a.gmt and a.out):
        parser.error("--membership, --gmt and --out are required")
    if len({x[0] for x in a.gmt}) != len(a.gmt):
        raise ValueError("Collection labels must be unique")
    with gzip.open(a.membership,"rt") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    universe={r["gene"] for r in rows}
    original, groups = defaultdict(set), defaultdict(set)
    for r in rows:
        original[int(r["leiden_6"])].add(r["gene"])
        groups[int(r[f"leiden_{a.resolution}"])].add(r["gene"])
    if len(rows)!=13237 or len(universe)!=13237 or len(original)!=136 or not all(g and g==g.upper() for g in universe):
        raise ValueError("Expected the corrected 13,237-gene atlas membership file")
    if any(len(original[c])!=n for c,n in {3:314,6:263,26:142,36:119}.items()) or "ELN" not in original[3] or "NKX2-5" not in original[6]:
        raise ValueError("Wrong revision of the Leiden memberships")
    if a.resolution=="2" and (len(groups[6])!=879 or len(groups[11])!=549
                               or "ELN" not in groups[6] or "NKX2-5" not in groups[11]):
        raise ValueError("Incorrect resolution 2 atlas memberships")
    ids=sorted(groups)
    n=np.array([len(groups[i]) for i in ids])[:,None]
    out, sources, coverage = [], {}, []
    for collection, path in a.gmt:
        path=Path(path)
        entries={}
        with path.open() as f:
            for line in f:
                if not line.strip(): continue
                term,link,*genes=line.rstrip("\r\n").split("\t")
                if term in entries: raise ValueError(f"Duplicate GMT term {term}")
                entries[term] = (link, {g.strip().upper() for g in genes if g.strip()} & universe)
        annotated=set().union(*(v[1] for v in entries.values()))
        tested={name:(link,g) for name,(link,g) in entries.items() if 10<=len(g)<=500}
        if not tested: raise ValueError(f"No eligible terms in {collection}")
        sources[collection]={"filename":path.name,"sha256":sha(path),"N_annotated":len(annotated),
                             "n_terms_input":len(entries),"n_terms_tested":len(tested)}
        term_names=list(tested)
        gs=[tested[t][1] for t in term_names]
        K=np.array([len(g) for g in gs])[None,:]
        na=np.array([len(groups[i]&annotated) for i in ids])[:,None]
        k=np.array([[len(groups[i]&g) for g in gs] for i in ids])
        N=len(universe)
        p=upper_p(k,N,K,n)
        pa=upper_p(k,len(annotated),K,na)
        for j,i in enumerate(ids):
            coverage.append((i,collection,int(n[j,0]),int(na[j,0]),len(annotated)))
        N0=n[:,0].repeat(len(gs))
        K0=np.tile(K[0],len(ids))
        e=N0*K0/N
        out.append(pd.DataFrame({"cluster":np.repeat(ids,len(gs)),"collection":collection,
            "term":np.tile(term_names,len(ids)),"cluster_n":N0,"background_N":N,"term_K":K0,
            "hits_k":k.ravel(),"expected":e,"fold":k.ravel()/e,"p":p.ravel(),
            "annotated_cluster_n":na[:,0].repeat(len(gs)),"annotated_background_N":len(annotated),
            "p_annotated":pa.ravel()}))
        print("COLLECTION_DONE",collection,len(tested),len(annotated),flush=True)
    t=pd.concat(out,ignore_index=True)
    t["q_global"]=false_discovery_control(t.p.to_numpy())
    t["q_annotated_global"]=false_discovery_control(t.p_annotated.to_numpy())
    report=t.loc[(t.q_global<=.05)&(t.hits_k>=3)].copy()
    report["passes_annotated_background"]=report.q_annotated_global.le(.05)
    report=report.sort_values(["cluster","collection","q_global","p","term"])
    a.out.mkdir(parents=True,exist_ok=False)
    t.to_csv(a.out/"all_tests.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0},float_format="%.9g")
    hit_map={}
    for collection,path in a.gmt:
        wanted=set(report.loc[report.collection.eq(collection),"term"])
        with open(path) as f:
            for line in f:
                if not line.strip(): continue
                term,link,*genes=line.rstrip("\r\n").split("\t")
                if term in wanted:
                    hit_map[(collection,term)]={g.strip().upper() for g in genes if g.strip()}
    report["hit_genes"]=[",".join(sorted(groups[c]&hit_map[(lib,t)])) for c,lib,t in zip(report.cluster,report.collection,report.term)]
    if any(len(x.split(","))!=k for x,k in zip(report.hit_genes,report.hits_k)):
        raise ValueError("Contributing gene counts disagree")
    report.to_csv(a.out/"significant_with_genes.tsv",sep="\t",index=False,float_format="%.9g")
    report.groupby(["cluster","collection"]).head(5).to_csv(a.out/"cluster_shortlist.tsv",sep="\t",index=False,float_format="%.9g")
    cov=pd.DataFrame(coverage,columns=["cluster","collection","cluster_n","annotated_cluster_n","annotated_background_N"])
    sig=report.groupby(["cluster","collection"]).agg(n_reported=("term","size"),
                    n_pass_annotated_background=("passes_annotated_background","sum")).reset_index()
    cov=cov.merge(sig,on=["cluster","collection"],how="left").fillna(0)
    cov.to_csv(a.out/"cluster_summary.tsv",sep="\t",index=False)
    if a.resolution=="2":
        x = pd.DataFrame([(int(r["leiden_6"]),int(r["leiden_2"])) for r in rows],
                         columns=["resolution_6","resolution_2"])
        link=x.value_counts().rename("n_shared").reset_index()
        link["fraction_fine"] = link.n_shared/link.resolution_6.map({i:len(g) for i,g in original.items()})
        link["fraction_coarse"] = link.n_shared/link.resolution_2.map({i:len(g) for i,g in groups.items()})
        link.sort_values(["resolution_6","n_shared","resolution_2"],ascending=[True,False,True]).to_csv(
            a.out/"resolution_6_to_2.tsv",sep="\t",index=False,float_format="%.9g")
    info=dict(membership_sha256=sha(a.membership),sources=sources,scipy=scipy.__version__,n_clusters=len(ids),resolution=float(a.resolution),
              N=len(universe),n_tests=len(t),n_reported=len(report),
              n_clusters_reported=int(report.cluster.nunique()),n_pass_annotated=int(report.passes_annotated_background.sum()),
              term_size_after_intersection=[10,500],BH_family="All clusters and retained terms in all specified collections, including zero overlaps",
              sensitivity="Same terms and correction, restricted within each collection to genes annotated to at least one of its input sets")
    (a.out/"audit.json").write_text(json.dumps(info,indent=2)+"\n")
    (a.out/"SHA256SUMS.txt").write_text("".join(f"{sha(p)}  {p.name}\n" for p in sorted(a.out.iterdir())))
    print("ATLAS_MSIGDB_SWEEP_PASS",json.dumps(info))


if __name__=="__main__":
    main()
