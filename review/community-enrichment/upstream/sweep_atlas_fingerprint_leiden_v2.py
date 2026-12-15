#!/usr/bin/env python3
"""Resolution and seed sensitivity on the existing atlas fingerprint graph."""
import argparse
import json
from importlib.metadata import version
from pathlib import Path

import igraph as ig
import leidenalg
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import triu
from sklearn.metrics import adjusted_rand_score
from umap import UMAP

from cluster_atlas_gene_fingerprints_v1 import ANCHORS, SEED, neighbors, sha

INPUTS = ("audit.json", "fingerprints.tsv.gz", "fingerprint_coordinates.tsv", "genes_and_clusters.tsv.gz", "anchor_neighbors.tsv")
RES = (1., 1.5, 2., 3., 4., 6.)
FIXED_ANCHORS = ("ELN", "NKX2-5")


def labels(g, edges, r, seed):
    return np.array(leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition,
                   weights=edges, resolution_parameter=r, seed=seed, n_iterations=-1).membership)


def jaccard(a,b):
    n = np.count_nonzero(a | b)
    return np.count_nonzero(a & b)/n if n else np.nan


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    sums = {name:digest for digest,name in (v.split() for v in (a.input/"SHA256SUMS.txt").read_text().splitlines())}
    checks = {f:sha(a.input/f) for f in INPUTS}
    if any(sums.get(f)!=checks[f] for f in INPUTS):
        raise ValueError("Input checksums differ from the original run")
    audit = json.loads((a.input/"audit.json").read_text())
    for package in ("umap-learn","igraph","leidenalg"):
        if version(package) != audit["packages"][package]:
            raise ValueError(f"Use the original run's {package} version: {audit['packages'][package]}")
    c = pd.read_csv(a.input/"genes_and_clusters.tsv.gz",sep="\t").set_index("gene",verify_integrity=True)
    c = c.loc[c.cluster.notna(),["cluster","UMAP1","UMAP2"]].sort_index()
    base = c.cluster.to_numpy(dtype=int)
    if len(c)!=audit["n_clustered"] or not set(FIXED_ANCHORS).issubset(c.index):
        raise ValueError("Unexpected original clustered gene set")
    meta = pd.read_csv(a.input/"fingerprint_coordinates.tsv",sep="\t")
    frames = pd.read_csv(a.input/"fingerprints.tsv.gz",sep="\t").set_index("gene",verify_integrity=True)
    if meta.axis.tolist()!=frames.columns.tolist() or not np.isfinite(c.to_numpy()).all():
        raise ValueError("Fingerprint coordinates or original UMAP scores differ")
    x = frames.loc[c.index].to_numpy(dtype=np.float32)
    k = audit["neighbors_excluding_self"]+1
    ids,dist,_ = neighbors(x,meta,k,audit["min_pair_shared_ages"])
    if not np.isfinite(dist).all():
        raise ValueError("Original graph lacks required finite neighbors")
    original_neighbors = pd.read_csv(a.input/"anchor_neighbors.tsv",sep="\t")
    for row in original_neighbors.itertuples(index=False):
        q = c.index.get_loc(row.anchor)
        if c.index[ids[q,row.rank]] != row.gene or not np.isclose(dist[q,row.rank], row.RMS, atol=1e-7, rtol=0):
            raise ValueError(f"Saved neighbor mismatch: {row.anchor} rank {row.rank}")
    print("SAVED_ANCHOR_NEIGHBORS_REPRODUCED",len(original_neighbors),flush=True)
    # Mirror the original public estimator path, including embedding-time graph changes.
    reducer = UMAP(n_neighbors=k,min_dist=.2,random_state=audit["seed"],n_jobs=1,
                   init="random",precomputed_knn=(ids,dist,None))
    replay_xy = reducer.fit_transform(np.nan_to_num(x))
    xy_max_diff = float(np.max(np.abs(replay_xy-c[["UMAP1","UMAP2"]].to_numpy())))
    e = triu(reducer.graph_,k=1).tocoo()
    g = ig.Graph(n=len(x),edges=list(zip(e.row.tolist(),e.col.tolist())),directed=False)
    weights = e.data.tolist()
    n_seed = 3
    replay_base = labels(g,weights,1.0,audit["seed"])
    baseline_ari = float(adjusted_rand_score(base,replay_base))
    if baseline_ari!=1.:
        raise ValueError(f"Original Leiden groups not reproduced: ARI {baseline_ari:.6f}")
    print("ORIGINAL_LEIDEN_PARTITION_REPRODUCED",flush=True)
    fit = {}
    for r in RES:
        fit[r] = [base] if r == 1.0 else [labels(g,weights,r,audit["seed"])]
        fit[r] += [labels(g,weights,r,audit["seed"]+i) for i in range(1,n_seed)]
        print("RESOLUTION_DONE",r,flush=True)
    primary = {r:lv[0] for r,lv in fit.items()}
    brief, detail, abrief = [], [], []
    for j,(r,ps) in enumerate(fit.items()):
        lv = ps[0]
        sizes = np.unique(lv,return_counts=True)[1]
        c[f"resolution_{r:g}"] = lv
        brief.append(dict(resolution=r,n_groups=len(sizes),median_size=float(np.median(sizes)),
                          largest=int(sizes.max()),n_groups_under_20=int((sizes<20).sum()),
                          min_ARI_vs_primary_seed=min(adjusted_rand_score(lv,p) for p in ps[1:])))
        for anchor in ANCHORS:
            if anchor not in c.index:
                continue
            pos = c.index.get_loc(anchor)
            group = lv==lv[pos]
            prior = fit[RES[j-1]][0] if j else None
            is_original = base == base[pos]
            abrief.append(dict(resolution=r,anchor=anchor,cluster=int(lv[pos]),size=int(group.sum()),
                               fraction_in_original=float(is_original[group].mean()),
                               min_seed_Jaccard=min(jaccard(group,p==p[pos]) for p in ps[1:]),
                               Jaccard_vs_previous_resolution=jaccard(group,prior==prior[pos]) if j else np.nan))
            for i in np.flatnonzero(group):
                detail.append((r,anchor,c.index[i],sum(p[i]==p[pos] for p in ps)))
    a.out.mkdir(parents=True,exist_ok=False)
    abrief = pd.DataFrame(abrief)
    for f,t in {"resolution_summary.tsv":pd.DataFrame(brief),"anchor_summary.tsv":abrief,
                "gene_membership.tsv.gz":c.reset_index(),"anchor_communities.tsv.gz":pd.DataFrame(detail,columns=[
                "resolution","anchor","gene","n_seeds_coassigned_of_3"])}.items():
        t.to_csv(a.out/f,sep="\t",index=False,na_rep="NA",
                 compression={"method":"gzip","mtime":0} if f.endswith(".gz") else None)
    fig,axs = plt.subplots(2,2,figsize=(10,8),layout="constrained",sharex=True,sharey=True)
    xy = c[["UMAP1","UMAP2"]].to_numpy()
    points = [c.index.get_loc(s) for s in FIXED_ANCHORS]
    for r,ax in zip((1.,2.,4.,6.),axs.flat):
        lab = primary[r]
        masks = [lab==lab[i] for i in points]
        ax.scatter(*xy.T,s=3,c="#bfc2c9",linewidths=0,alpha=.5,rasterized=True)
        for mask,color,i,symbol in zip(masks,("#c85200","#2159a0"),points,FIXED_ANCHORS):
            ax.scatter(*xy[mask].T,s=5,c=color,linewidths=0,alpha=.7,rasterized=True)
            ax.scatter(*xy[i],s=36,c=color,edgecolor="white",linewidth=.8,zorder=5)
            ax.annotate(symbol,xy[i],xytext=(5,4),textcoords="offset points",fontsize=8,
                        bbox={"facecolor":"white","edgecolor":"none","alpha":.82,"pad":1},zorder=6)
        ax.set(xticks=[],yticks=[],title=f"Resolution {r:g}: ELN {masks[0].sum():,} | NKX2-5 {masks[1].sum():,}")
    fig.suptitle("One UMAP, four views of the same fingerprint graph")
    fig.savefig(a.out/"atlas_fingerprint_resolution_UMAP.jpg",dpi=190)
    plt.close(fig)
    np.savez_compressed(a.out/"replayed_weighted_graph.npz",genes=c.index.to_numpy(dtype=str),
                        row=e.row,col=e.col,weight=e.data)
    info = dict(source_files_sha256=checks,baseline_ARI=baseline_ari,resolutions=RES,
                replay_umap_max_coordinate_difference=xy_max_diff,n_anchor_neighbors_verified=len(original_neighbors),
                seeds=[audit["seed"]+i for i in range(n_seed)],n_genes=len(c),n_edges=len(weights),
                interpretation="Seed robustness is conditional on this fixed graph, not replication across images or embryos.")
    (a.out/"audit.json").write_text(json.dumps(info,indent=2)+"\n")
    (a.out/"SHA256SUMS.txt").write_text("".join(f"{sha(f)}  {f.name}\n" for f in sorted(a.out.iterdir())))
    print("ATLAS_FINGERPRINT_LEIDEN_SWEEP_PASS",json.dumps(info))
    print(abrief[abrief.anchor.isin(FIXED_ANCHORS)].to_csv(sep="\t",index=False,na_rep="NA"),end="")


if __name__ == "__main__":
    main()
