#!/usr/bin/env python3
"""Cluster joint signed anatomical fingerprints across all Visium images."""
import argparse
import hashlib
import json
from importlib.metadata import version
from pathlib import Path

import h5py
from anndata.io import read_elem, sparse_dataset
import igraph as ig
import leidenalg
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix, triu
from scipy.spatial import cKDTree
from scipy.stats import rankdata
from umap import UMAP

AGES = (4, 5, 7, 13, 16, 20)
ANCHORS = ("ELN", "JAG1", "FOXC1", "FOXC2", "FBLN5", "NKX2-5", "HACD1", "CTNNA3", "RBM38", "CASZ1")
SEED = 20261206
GV = "Great vessel"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def field(t, *names):
    for name in names:
        if name in t:
            return np.asarray(t[name].astype(str), dtype=str)
    raise ValueError(f"Missing field: {names}")


def geometric_half(d):
    s = np.sort(np.round(d, 6))
    i = np.arange(1, len(s))
    i = i[(s[:-1] < s[1:]) & (i >= 5) & (len(s) - i >= 5)]
    if not len(i):
        return None
    k = i[np.argmin(np.abs(i - len(s) / 2))]
    return np.round(d, 6) <= s[k-1]


def biserial(x, target):
    a = int(target.sum())
    b = len(target) - a
    ranks = rankdata(x, axis=0)
    return 2 * (ranks[target].sum(axis=0) - a * (a+1)/2) / (a*b) - 1


def source_axes(labels, xy):
    if len(xy) < 10 or not np.isfinite(xy).all() or len(np.unique(xy, axis=0)) != len(xy):
        raise ValueError("Invalid tissue coordinates or fewer than ten spots in section")
    gv = labels == GV
    for name in sorted(set(labels)):
        loc = labels == name
        if min(loc.sum(), (~loc).sum()) >= 5:
            yield name, "whole", "target_vs_rest", np.ones(len(loc), dtype=bool), loc
        if loc.sum() < 10:
            continue
        if name != GV and gv.sum() >= 5:
            d, ref = cKDTree(xy[gv]).query(xy[loc])[0], "nearest_Great_vessel"
        elif (~loc).any():
            d, ref = cKDTree(xy[~loc]).query(xy[loc])[0], "nearest_other_niche"
        else:
            # Single-label section: a geometry-only proxy for footprint edge.
            tree = cKDTree(xy)
            nn = tree.query(xy, k=2)[0][:, 1]
            count = tree.query_ball_point(xy, 1.25*np.median(nn), return_length=True)
            edge = count < 7  # center plus six neighbors on the Visium hexagonal grid
            d, ref = cKDTree(xy[edge]).query(xy[loc])[0], "section_footprint_edge"
        half = geometric_half(d)
        if half is not None:
            yield name, "within", ref, loc, half


def collect(folder, ages):
    axes, scores, inventory, inputs, universe = [], [], [], {}, set()
    for age in ages:
        stem = f"Visium_{age}PCW" + ("_FFPE" if age == 16 else "")
        paths = [folder/f"{stem}_{suffix}.h5ad" for suffix in ("raw", "lognormalised")]
        for path in paths:
            inputs[path.name] = sha(path)
        with h5py.File(paths[0]) as rr, h5py.File(paths[1]) as ll:
            ro, lo = [read_elem(h["obs"]) for h in (rr, ll)]
            rv, lv = [read_elem(h["var"]) for h in (rr, ll)]
            if set(ro.index) != set(lo.index) or not ro.index.is_unique or not lo.index.is_unique:
                raise ValueError("Raw/log spot identities do not reconcile")
            raw_order = ro.index.get_indexer(lo.index)
            ss, rsy = [field(v, "SYMBOL", "gene_symbols", "symbol", "feature_name").astype(object)
                       for v in (lv,rv)]
            ss = np.char.upper(np.char.strip(ss.astype(str)))
            rsy = np.char.upper(np.char.strip(rsy.astype(str)))
            sym = pd.Index(ss)
            rsym = pd.Index(rsy)
            good = ~sym.duplicated(keep=False) & ~sym.isin(["", "NAN", "NONE", "<NA>"])
            rmap = pd.Series(np.arange(len(rsym)), index=rsym).loc[~rsym.duplicated(keep=False)]
            if age == 20:
                labels = field(lo,"region")
            else:
                labels = field(lo,"annotation_final","fine_region","region_label")
            sample = field(lo,"sample","sample_id","section_id","section")
            donor = field(lo,"donor","donor_id","individual_id")
            tissue = (np.isin(np.char.lower(field(lo,"in_tissue")),["1","1.0","true","yes"])
                      if "in_tissue" in lo else np.ones(len(lo),dtype=bool))
            obsm = ll["obsm"]
            xy = read_elem(obsm["X_spatial"] if "X_spatial" in obsm else obsm["spatial"])[:, :2]
            if age == 20 and set(labels[tissue]) != {"Left ventricle"}:
                raise ValueError("20 PCW Left ventricle annotation does not match the reader")
            use = np.flatnonzero(good & sym.isin(rmap.index))
            symbols = sym[use]
            universe.update(symbols)
            raw_cols = rmap.loc[symbols].to_numpy()
            raw, log = [sparse_dataset(h["X"]) if isinstance(h["X"],h5py.Group) else h["X"] for h in (rr,ll)]
            for sid in sorted(set(sample[tissue])):
                ix = np.flatnonzero(tissue & (sample == sid))
                if len(set(donor[ix])) != 1:
                    raise ValueError(f"Image maps to multiple donors: {sid}")
                raw_ix = raw_order[ix]
                reorder = np.argsort(raw_ix)
                rx = csr_matrix(raw[raw_ix[reorder], :])[np.argsort(reorder)][:, raw_cols]
                lx = csr_matrix(log[ix, :])[:, use]
                if not np.isfinite(rx.data).all() or not np.isfinite(lx.data).all() or min(rx.data.min(),lx.data.min()) < 0:
                    raise ValueError(f"Invalid expression values: {sid}")
                rx.eliminate_zeros()
                lx.eliminate_zeros()
                q = (rx.getnnz(axis=0) >= max(10, int(np.ceil(.02 * len(ix))))) & (np.asarray(rx.sum(axis=0)).ravel() >= 20)
                lx = lx[:, q].tocsc()
                del rx
                if not q.any() or np.any(lx.getnnz(axis=0) == 0):
                    raise ValueError(f"Missing normalized expression for a qualified gene: {sid}")
                image = f"{age}PCW|{sid}"
                first = len(axes)
                for niche, kind, ref, region, target in source_axes(labels[ix], xy[ix]):
                    x = lx[np.flatnonzero(region), :].tocsc()
                    vals = np.concatenate([biserial(x[:,j:j+256].toarray(),target)
                                           for j in range(0,x.shape[1],256)])
                    key = f"{image}|{niche}|{kind}"
                    axes.append(dict(axis=key,image=image,pcw=age,assay="FFPE" if age==16 else "standard",
                                     sample=sid,donor=donor[ix[0]],niche=niche,kind=kind,
                                     reference=ref,n_target=int(target.sum()),n_rest=len(target)-int(target.sum())))
                    scores.append(pd.Series(vals.astype(np.float32),index=symbols[q],name=key))
                inventory.append(dict(image=image,pcw=age,sample=sid,donor=donor[ix[0]],n_spots=len(ix),
                                      n_qualified=int(q.sum()),n_axes=len(axes)-first))
                if len(axes) == first:
                    raise ValueError(f"No supported fingerprint coordinates for image {image}")
                print(image, len(ix), int(q.sum()), len(axes)-first, flush=True)
    frame = pd.concat(scores, axis=1).reindex(sorted(universe))
    frame.index.name = "gene"
    return frame, pd.DataFrame(axes), pd.DataFrame(inventory), inputs


def weights(meta):
    n = meta.groupby(["image","kind"])["axis"].transform("size")
    views = meta.groupby("image").kind.transform("nunique")
    return (1/(n*views)).to_numpy(np.float32)


def neighbors(x, meta, k, min_ages):
    support = np.isfinite(x)
    v = np.where(support,x,0).astype(np.float32)
    w = weights(meta)
    s = support.astype(np.float32)
    vw, vv = v*w, v*v*w
    ids = np.empty((len(v),k),dtype=np.int32)
    distances = np.empty_like(ids,dtype=np.float32)
    shared_stages = np.empty_like(ids,dtype=np.int16)
    image_cols = ~meta.image.duplicated()
    # Missingness must be image-wide, not vary by coordinate within one image.
    for image in meta.image.unique():
        check = support[:, meta.image.eq(image)]
        if np.any(check != check[:, :1]):
            raise ValueError("Nonuniform support within an image")
    image_obs = s[:,image_cols]
    stage = meta.loc[image_cols,"pcw"].to_numpy()
    groups = [image_obs[:,stage==age].copy() for age in sorted(set(stage))]
    for start in range(0,len(v),192):
        stop = min(start+192,len(v))
        sl = slice(start,stop)
        n = vv[sl]@s.T + s[sl]@vv.T - 2*(vw[sl]@v.T)
        d = (s[sl]*w)@s.T
        c = sum((g[sl]@g.T > 0).astype(np.int16) for g in groups)
        dist = np.full_like(n,np.inf)
        np.divide(np.maximum(n,0),d,out=dist,where=(c>=min_ages)&(d>0))
        row = np.arange(stop-start)
        dist[row,start+row] = -1  # self explicitly first, even with ties
        ix = np.argsort(dist,axis=1,kind="stable")[:,:k]
        selected = np.take_along_axis(dist,ix,axis=1)
        ids[sl], distances[sl], shared_stages[sl] = ix, np.sqrt(np.maximum(selected,0)), np.take_along_axis(c,ix,axis=1)
    return ids, distances, shared_stages


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--atlas",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--griffin",type=Path,help="Optional table with canonical_symbol column")
    p.add_argument("--devmap",type=Path,help="Optional frozen registry with gene column")
    p.add_argument("--stages",default="4,5,7,13,16,20")
    p.add_argument("--neighbors",type=int,default=30)
    p.add_argument("--self-test",action="store_true")
    a = p.parse_args()
    if a.self_test:
        i,j = np.meshgrid(np.arange(6),np.arange(6)); xy = np.column_stack([(i+.5*(j%2)).ravel(),(.8660254*j).ravel()])
        axes = list(source_axes(np.repeat("LV",len(xy)),xy))
        assert axes[0][1:3] == ("within","section_footprint_edge")
        split = geometric_half(np.arange(12))
        np.testing.assert_allclose(biserial(np.arange(12)[:,None],split),[-1])
        z = np.array([[0,0,np.nan],[0,1,1],[.5,0,np.nan]],dtype=np.float32)
        meta = pd.DataFrame(dict(axis=["a","b","c"],image=["A","B","C"],kind=["whole"]*3,pcw=[4,5,7]))
        ix,ds,n = neighbors(z,meta,2,2)
        assert ix[0].tolist()==[0,2] and n[0,1]==2
        np.testing.assert_allclose(ds[0,1],np.sqrt(.125))
        print("ATLAS_GENE_FINGERPRINT_SYNTHETIC_PASS")
        return
    if not a.atlas or not a.out or a.neighbors < 3:
        p.error("--atlas, --out and at least three neighbors are required")
    ages = tuple(sorted(set(map(int,a.stages.split(",")))))
    if len(ages) < 2 or not set(ages).issubset(AGES):
        p.error("Select at least two atlas ages")
    frame, meta, inventory, inputs = collect(a.atlas,ages)
    if ages == AGES:
        got = inventory.groupby("pcw").n_spots.agg(["size","sum"])
        expected = [(1,413),(2,1331),(10,8969),(2,3548),(2,19633),(3,6767)]
        if list(got.itertuples(index=False,name=None)) != expected:
            raise ValueError(f"The full atlas run must match the reader image/spot inventory: {got.to_dict()}")
    if set(inventory.pcw)!=set(ages) or meta.axis.duplicated().any():
        raise ValueError("Invalid stage or axis inventory")
    minimum = max(2,len(ages)-1)
    common = max(2,2*minimum-len(ages))
    counts = pd.DataFrame({f"n_images_{age}PCW":frame.loc[:,meta.loc[meta.pcw.eq(age)&~meta.image.duplicated(),"axis"]].notna().sum(axis=1)
                           for age in ages})
    counts["n_ages"] = counts.gt(0).sum(axis=1)
    keep = counts.n_ages.ge(minimum)
    while True:
        x = frame.loc[keep].to_numpy()
        if len(x) <= a.neighbors:
            raise ValueError("Too few qualified fingerprints for clustering")
        ids, dd, support = neighbors(x,meta,a.neighbors+1,common)
        viable = np.isfinite(dd).all(axis=1)
        if viable.all():
            break
        keep.loc[keep] = viable
    print("FINGERPRINT_NEIGHBORS_PASS", len(x), flush=True)
    reducer = UMAP(n_neighbors=a.neighbors+1, min_dist=.2, random_state=SEED, n_jobs=1,
                   init="random", precomputed_knn=(ids,dd,None))
    xy = reducer.fit_transform(np.nan_to_num(x))  # graph and distances are supplied; this array only initializes UMAP
    e = triu(reducer.graph_,k=1).tocoo()
    g = ig.Graph(n=len(x),edges=list(zip(e.row.tolist(),e.col.tolist())),directed=False)
    ld = leidenalg.find_partition(g,leidenalg.RBConfigurationVertexPartition,weights=e.data.tolist(),
                                  resolution_parameter=1.0,seed=SEED,n_iterations=-1)
    if not np.isfinite(xy).all() or min(g.degree())==0:
        raise ValueError("Disconnected singleton or invalid visualization")
    coords = pd.DataFrame(dict(cluster=ld.membership,UMAP1=xy[:,0],UMAP2=xy[:,1]),index=frame.index[keep])
    c = counts.join(coords).reset_index()
    c["cluster"] = c.cluster.astype("Int64")
    c["cluster_status"] = np.where(c.cluster.notna(), "clustered",
                                   np.where(c.n_ages < minimum, "fewer_than_required_ages",
                                            "fewer_than_required_shared_support_neighbors"))
    for name,path,col in [("in_Griffin99",a.griffin,"canonical_symbol"),("in_DevMap",a.devmap,"gene")]:
        if path:
            inputs[path.name] = sha(path)
            c[name] = c.gene.isin(pd.read_csv(path,sep="\t")[col].str.strip().str.upper())
    a.out.mkdir(parents=True,exist_ok=False)
    files = {"fingerprints.tsv.gz":frame.reset_index(),"fingerprint_coordinates.tsv":meta,
             "image_coverage.tsv":inventory,"genes_and_clusters.tsv.gz":c,
             "cluster_summary.tsv":c.dropna(subset=["cluster"]).groupby("cluster").agg(
                  n_genes=("gene","size"),anchors=("gene",lambda x:", ".join(sorted(set(x)&set(ANCHORS))))).reset_index(),
             "cluster_mean_fingerprints.tsv.gz":frame.loc[keep].groupby(coords.cluster).mean().reset_index()}
    names = frame.index[keep].to_numpy()
    files["anchor_neighbors.tsv"] = pd.DataFrame(
        [(gene,j,names[t],float(dd[i,j]),int(support[i,j]),int(ld.membership[t]))
         for i,gene in enumerate(names) if gene in ANCHORS for j,t in enumerate(ids[i,1:],1)],
        columns=["anchor","rank","gene","RMS","shared_ages","cluster"])
    for name,table in files.items():
        table.to_csv(a.out/name,sep="\t",index=False,na_rep="NA",
                     compression={"method":"gzip","mtime":0} if name.endswith(".gz") else None)
    fig,ax=plt.subplots(figsize=(8.5,7),layout="constrained")
    ax.scatter(xy[:,0],xy[:,1],c=ld.membership,cmap="tab20",s=3,alpha=.60,linewidths=0)
    for offset,gene in enumerate(ANCHORS):
        if gene in coords.index:
            z=coords.loc[gene,["UMAP1","UMAP2"]].to_numpy()
            ax.scatter(*z,s=45,facecolor="white",edgecolor="#161616",zorder=5)
            ax.annotate(gene,z,xytext=(6,6 if offset%2 else -10),textcoords="offset points",fontsize=8,zorder=6)
    ax.set(xticks=[],yticks=[],xlabel="UMAP 1",ylabel="UMAP 2",title="Developmental cardiac gene fingerprints")
    ax.text(.01,.99,f"{len(x):,} genes | {len(inventory)} images | {', '.join(map(str,ages))} PCW",
            transform=ax.transAxes,va="top",fontsize=9)
    fig.savefig(a.out/"atlas_gene_fingerprint_UMAP.png",dpi=190)
    plt.close(fig)
    audit=dict(ages=ages,n_images=len(inventory),n_spots=int(inventory.n_spots.sum()),n_features=len(meta),
               n_gene_universe=len(frame),n_clustered=len(x),n_clusters=len(ld),min_gene_ages=minimum,
               min_pair_shared_ages=common,neighbors_excluding_self=a.neighbors,seed=SEED,
               distance="RMS over shared observed coordinates, equal image weight and equal view weight within image",
               interpretation="Leiden on the weighted neighbor graph, UMAP for visualization only. Geometry is section-relative.",
               packages={s:version(s) for s in ("anndata","h5py","igraph","leidenalg","umap-learn","numpy","pandas","scipy")},
               inputs=inputs)
    (a.out/"audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    (a.out/"SHA256SUMS.txt").write_text("".join(f"{sha(f)}  {f.name}\n" for f in sorted(a.out.iterdir())))
    print("ATLAS_GENE_FINGERPRINT_CLUSTERING_PASS",json.dumps(audit),flush=True)


if __name__ == "__main__":
    main()
