#!/usr/bin/env python3
"""Rebuild the atlas graph without a privileged anatomical landmark."""
import argparse
from importlib.metadata import version
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import triu, save_npz
from sklearn.metrics import adjusted_rand_score
from umap import UMAP
import igraph as ig

from cluster_atlas_gene_fingerprints_v1 import neighbors, sha
from sweep_atlas_fingerprint_leiden_v2 import labels, jaccard, RES, FIXED_ANCHORS

SOURCES = ("fingerprints.tsv.gz", "fingerprint_coordinates.tsv", "audit.json")


def fit(x, meta, k, shared, seed):
    ids, dd, support = neighbors(x, meta, k+1, shared)
    if not np.isfinite(dd).all():
        raise ValueError("Insufficient finite neighbors after matching both configurations")
    reducer = UMAP(n_neighbors=k+1, min_dist=.2, random_state=seed, n_jobs=1,
                   init="random", precomputed_knn=(ids, dd, None))
    xy = reducer.fit_transform(np.nan_to_num(x))
    edge = triu(reducer.graph_, k=1).tocoo()
    graph = ig.Graph(n=len(x), edges=list(zip(edge.row.tolist(), edge.col.tolist())), directed=False)
    if not np.isfinite(xy).all() or min(graph.degree())==0:
        raise ValueError("Invalid embedding or isolated vertex")
    return graph, edge.data.tolist(), xy, reducer.graph_, ids, dd, support


def run(src, out, fixture=False):
    checks = {n:sha(src/n) for n in SOURCES}
    expected = {n:h for h,n in (s.split() for s in (src/"SHA256SUMS.txt").read_text().splitlines())}
    if any(expected.get(n)!=h for n,h in checks.items()):
        raise ValueError("Source checksums failed")
    audit = json.loads((src/"audit.json").read_text())
    packages = {n:version(n) for n in ("umap-learn","igraph","leidenalg","numpy","scipy","pandas","scikit-learn")}
    if not fixture and any(audit["packages"][n]!=packages[n] for n in ("umap-learn","igraph","leidenalg")):
        raise ValueError("Use the original atlas package versions for UMAP and Leiden")
    meta = pd.read_csv(src/"fingerprint_coordinates.tsv",sep="\t")
    frame = pd.read_csv(src/"fingerprints.tsv.gz",sep="\t",keep_default_na=False,na_values=["NA"]).set_index("gene",verify_integrity=True)
    if meta.axis.tolist()!=frame.columns.tolist():
        raise ValueError("Mismatched fingerprint axes")
    whole = meta[meta.kind.eq("whole")].reset_index(drop=True)
    matched = meta[meta.image.isin(whole.image)].reset_index(drop=True)
    excluded = sorted(set(meta.image)-set(whole.image))
    if not fixture and (whole.image.nunique()!=17 or len(excluded)!=3 or
                        sorted(whole.pcw.unique())!=[4,5,7,13,16] or
                        any(not e.startswith("20PCW|") for e in excluded)):
        raise ValueError("Unexpected atlas coverage")
    ages = sorted(whole.pcw.unique())
    required, shared = (2,2) if fixture else (4,4)
    stage_masks = pd.DataFrame({f"n_images_{age}PCW":
        frame[whole[whole.pcw.eq(age)].drop_duplicates("image").axis].notna().sum(axis=1)
        for age in ages})
    keep = stage_masks.index[stage_masks.gt(0).sum(axis=1).ge(required)].sort_values()
    k, seed = audit["neighbors_excluding_self"], audit["seed"]
    for image, m in matched.groupby("image"):
        h = frame[m.axis].notna()
        if not h.eq(h.iloc[:,0], axis=0).all().all():
            raise ValueError(f"Views differ in gene support in {image}")
    n_eligible = len(keep)
    while True:
        if len(keep)<=k:
            raise ValueError("Too few eligible genes")
        _, d, _ = neighbors(frame.loc[keep,whole.axis].to_numpy(dtype=np.float32),whole,k+1,shared)
        viable = np.isfinite(d).all(axis=1)
        if viable.all():
            break
        keep = keep[viable]
    if not set(FIXED_ANCHORS).issubset(keep):
        raise ValueError("Anchor excluded from matched universe")
    print("MATCHED_UNIVERSE_READY",len(keep),"images",whole.image.nunique(),flush=True)
    out.mkdir(parents=True,exist_ok=False)
    tables, results, node_rows, near, anchor_rows, fingerprints = {}, {}, [], [], [], []
    for name, axes in (("niche_only",whole),("within_view_control",matched)):
        x = frame.loc[keep,axes.axis]
        graph, w, xy, sparse, ids, dd, support = fit(x.to_numpy(dtype=np.float32),axes,k,shared,seed)
        tab = stage_masks.loc[keep].copy()
        tab["UMAP1"],tab["UMAP2"] = xy.T
        results[name] = {}
        save_npz(out/f"{name}_weighted_graph.npz",sparse)
        for a in FIXED_ANCHORS:
            i = keep.get_loc(a)
            near.extend((name,a,j,keep[ids[i,j]],float(dd[i,j]),int(support[i,j])) for j in range(1,k+1))
        for r in RES:
            ps = [labels(graph,w,r,seed+i) for i in range(3)]
            base = ps[0]
            results[name][r] = base
            tab[f"leiden_{r:g}"] = base
            node_rows.append((name,r,len(np.unique(base)),min(adjusted_rand_score(base,p) for p in ps[1:])))
            for a in FIXED_ANCHORS:
                i = keep.get_loc(a)
                mask = base==base[i]
                stable = np.logical_and.reduce([p==p[i] for p in ps])
                anchor_rows.append((name,r,a,int(base[i]),int(mask.sum()),int(stable.sum()),
                                    min(jaccard(mask,p==p[i]) for p in ps[1:])))
                if r==6 and name=="niche_only":
                    tab[f"{a}_r6_seed_count"] = sum((p==p[i]).astype(int) for p in ps)
                    (out/f"STRING_{a}_r6_all3seeds_noanchor.txt").write_text("".join(f"{g}\n" for g in keep[stable] if g!=a))
                    for scope, select in (("primary",mask),("all_three_seeds",stable)):
                        z = x.loc[keep[select]]
                        for axis, n, avg in zip(z.columns,z.count(),z.mean()):
                            fingerprints.append((a,scope,axis,int(n),float(avg)))
            print("RESOLUTION_DONE",name,r,flush=True)
        tables[name] = tab
        tab.to_csv(out/f"{name}_memberships.tsv.gz",sep="\t",compression={"method":"gzip","mtime":0})
    c = []
    for r in RES:
        x,y = (results[n][r] for n in tables)
        for a in FIXED_ANCHORS:
            i = keep.get_loc(a)
            c.append((r,a,adjusted_rand_score(x,y),jaccard(x==x[i],y==y[i])))
    def write(rows,cols,name):
        pd.DataFrame(rows,columns=cols.split()).to_csv(out/name,sep="\t",index=False,na_rep="NA")
    write(c,"resolution anchor ARI_between_graphs anchor_membership_Jaccard","view_comparison.tsv")
    write(node_rows,"graph resolution communities min_seed_ARI","resolution_summary.tsv")
    write(anchor_rows,"graph resolution anchor cluster n_genes n_all_three_seeds min_seed_Jaccard","anchor_summary.tsv")
    write(near,"graph anchor rank gene distance n_shared_ages","anchor_neighbors.tsv")
    pd.DataFrame(fingerprints,columns=["anchor","membership","axis","n_genes","mean_score"]).merge(
        whole,on="axis",validate="many_to_one").to_csv(out/"niche_only_anchor_fingerprints.tsv",sep="\t",index=False)
    (out/"STRING_matched_background.txt").write_text("".join(f"{g}\n" for g in keep))
    fig, axs = plt.subplots(2,3,figsize=(13,8),layout="constrained")
    for row,(name,t) in enumerate(tables.items()):
        for ax,r in zip(axs[row],(1,3,6)):
            groups=t[f"leiden_{r}"]
            ax.scatter(t.UMAP1,t.UMAP2,c=groups,cmap="turbo",s=3,alpha=.65,linewidths=0)
            for a in FIXED_ANCHORS:
                xx,yy=t.loc[a,["UMAP1","UMAP2"]]
                ax.scatter(xx,yy,c="black",s=14)
                ax.annotate(a,(xx,yy),xytext=(4,4),textcoords="offset points",fontsize=7)
            ax.set_title(f"{'Niche specificity' if row==0 else 'Within-view control'} | resolution {r}")
            ax.set(xticks=[],yticks=[])
    fig.savefig(out/"atlas_niche_and_control_UMAP.png",dpi=200)
    plt.close(fig)
    info = dict(input_sha256=checks, n_images=int(whole.image.nunique()),excluded_images=excluded,
                ages=[int(a) for a in ages],n_eligible_before_neighbor_gate=n_eligible,n_genes=len(keep),
                n_whole_features=len(whole),n_control_features=len(matched),min_gene_ages=required,
                min_pair_shared_ages=shared,neighbors=k,seeds=list(range(seed,seed+3)),packages=packages,
                interpretation="The primary graph has no spatial landmark. The matched control adds the original within-niche view. The comparison isolates addition of that view, not the landmark alone.")
    (out/"audit.json").write_text(json.dumps(info,indent=2)+"\n")
    (out/"SHA256SUMS.txt").write_text("".join(f"{sha(p)}  {p.name}\n" for p in sorted(out.iterdir())))
    print("ATLAS_NICHE_GRAPH_REPLAY_PASS",json.dumps(info),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--atlas-results",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--fixture",action="store_true",help="Limited nonproduction fixture with two-age support")
    a=p.parse_args()
    run(a.atlas_results,a.out,a.fixture)
