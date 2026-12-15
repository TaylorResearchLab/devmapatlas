#!/usr/bin/env python3
"""UseCase1 anatomical self-organizing maps for early human-heart Visium.

Unsupervised spot SOM per section: H5AD log1p expression -> qualified variable
features -> z-scores -> PCA -> batch SOM. Native anatomical annotations are
NEVER used to fit the SOM. Post hoc each SOM neuron receives a distribution of
native annotations; independent per-gene region-versus-rest and node-profile
association scores identify plausible anatomical marker genes.

All per-spot source values, native anatomical groups, provenance and exact
source joins are checked against the accepted UseCase1 4/5-PCW review ZIP.
Results are descriptive. No spatially naive spot permutation p-values.
"""
from __future__ import annotations
import argparse
import gzip
import io
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import yaml
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.stats import rankdata
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_mutual_info_score

from plot_early_heart_visium_v1 import (
    EXPECTED_SECTIONS, SECTION_ORDER, config_value, candidate_names,
    list_1d_columns, resolve_column, find_spatial, read_matrix_x, sha256,
)

ANCHORS = ("GATA5", "JAG1", "GATA6", "LZTR1", "POGZ", "CIC", "PELO", "IREB2", "FAM76A")
CMAP = plt.get_cmap("viridis")


def archive_table(archive: Path, suffix: str) -> pd.DataFrame:
    with ZipFile(archive) as z:
        names = [n for n in z.namelist() if n.endswith("/" + suffix)]
        if len(names) != 1:
            raise ValueError(f"Expected one {suffix} in source ZIP; found {names}")
        with z.open(names[0]) as f:
            data = f.read()
            if suffix.endswith(".gz"):
                data = gzip.decompress(data)
            return pd.read_csv(io.BytesIO(data), sep="\t")


def accepted_data(archive: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    spot = archive_table(archive, "usecase1_spot_expression.tsv.gz")
    source = archive_table(archive, "usecase1_source_inventory.tsv")
    fields = ["sample_id", "spatial_x", "spatial_y", "region_label"]
    if not set(fields).issubset(spot):
        raise ValueError("Accepted spot table missing spatial labels")
    if len(spot) != 1744:
        raise ValueError(f"Accepted spot table expected 1744 rows, found {len(spot)}")
    if sorted(spot.sample_id.unique()) != sorted(SECTION_ORDER):
        raise ValueError("Incorrect accepted tissue section IDs")
    if source.sample_id.duplicated().any() or sorted(source.sample_id) != sorted(SECTION_ORDER):
        raise ValueError("Unexpected source inventory section coverage")
    return spot, source


def exact_unique_symbols(h5: h5py.File, field: str, n_vars: int) -> tuple[np.ndarray, np.ndarray]:
    cols = list_1d_columns(h5["var"])
    if field not in cols:
        raise ValueError(f"Expected audited var symbol field {field} not present")
    symbols = np.array([str(v).strip().upper() for v in cols[field]], dtype=object)
    if len(symbols) != n_vars:
        raise ValueError("Feature length mismatch")
    counts = pd.Series(symbols).value_counts()
    keep = np.asarray([(bool(v) and v != "NAN" and counts[v] == 1) for v in symbols])
    return symbols, keep


def align_h5ad_to_spots(h5: h5py.File, record: pd.Series,
                        accepted: pd.DataFrame, n_obs: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return H5AD row indices ordered like the accepted spot table."""
    obs = list_1d_columns(h5["obs"])
    raw_sample = str(record.sample_field)
    raw_region = str(record.region_field)
    if raw_sample not in obs or raw_region not in obs:
        raise ValueError("Expected audited source metadata field missing")
    field = str(record.spatial_field)
    if "obsm" not in h5 or field not in h5["obsm"]:
        raise ValueError(f"Expected audited spatial coordinate field {field} missing")
    xy = np.asarray(h5["obsm"][field][()])
    if xy.ndim != 2 or xy.shape[0] != n_obs or xy.shape[1] < 2:
        raise ValueError("Unexpected audited spatial coordinate shape")
    sam = np.array([str(v) for v in obs[raw_sample]])
    region = np.array([str(v) for v in obs[raw_region]])
    tissue = np.asarray(obs.get("in_tissue", np.ones(n_obs))).astype(float) > 0
    indices = np.flatnonzero((sam == str(record.sample_id)) & tissue)
    if len(indices) != len(accepted):
        raise ValueError(f"{record.sample_id}: in-tissue count mismatch")
    coords = xy[indices, :2].astype(float)
    tree = cKDTree(coords)
    desired = accepted[["spatial_x", "spatial_y"]].to_numpy(float)
    dist, sel = tree.query(desired, k=1)
    if np.max(dist) > 1e-5 or len(set(map(int, sel))) != len(sel):
        raise ValueError(f"{record.sample_id}: coordinate join not 1:1")
    rows = indices[sel]
    if not np.array_equal(region[rows], accepted.region_label.to_numpy(str)):
        raise ValueError(f"{record.sample_id}: anatomical annotation mismatch")
    return rows, desired, region[rows]


def extract_whole_section(path: Path, record: pd.Series,
                          accepted: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, dict]:
    with h5py.File(path, "r") as h5:
        X = read_matrix_x(h5)
        rows, _, _ = align_h5ad_to_spots(h5, record, accepted, X.shape[0])
        symbols, unique = exact_unique_symbols(h5, str(record.symbol_field), X.shape[1])
        idx = np.flatnonzero(unique)
        values = X[rows, :][:, idx].toarray().astype(np.float32)
        if not np.isfinite(values).all() or np.min(values) < 0:
            raise ValueError("Invalid normalized expression from H5AD")
        genes = symbols[idx]
    checks = {}
    for g in ["LZTR1", "POGZ", "CIC", "PELO", "IREB2", "FAM76A"]:
        index = np.flatnonzero(genes == g)
        if len(index) != 1:
            raise ValueError(f"Audited marker {g} not unique in source")
        delta = float(np.max(np.abs(values[:, index[0]] - accepted[g].to_numpy(float))))
        if delta > 1e-5:
            raise ValueError(f"Accepted expression mismatch {g}, max={delta}")
        checks[g] = delta
    return values, genes, checks, int(X.shape[1])


def prepare_som_input(x: np.ndarray, genes: np.ndarray,
                      n_variable: int, n_components: int, seed: int):
    n = len(x)
    ndet = np.count_nonzero(x > 0, axis=0)
    min_det = max(10, int(np.ceil(.02 * n)))
    var = x.var(axis=0)
    eligible = np.flatnonzero((ndet >= min_det) & (var > 1e-10))
    if len(eligible) < 25:
        raise RuntimeError(f"Only {len(eligible)} features qualified for SOM")
    chosen = eligible[np.argsort(var[eligible], kind="stable")[-min(n_variable, len(eligible)):]]
    chosen.sort()
    z = x[:, chosen].astype(np.float64)
    z = (z - z.mean(axis=0)) / np.maximum(z.std(axis=0), 1e-6)
    np.clip(z, -4.0, 4.0, out=z)
    n_pcs = min(n_components, n - 1, z.shape[1])
    pcs = PCA(n_components=n_pcs, svd_solver="randomized", random_state=seed).fit_transform(z)
    return pcs, chosen, eligible, min_det


def train_som(z: np.ndarray, side: int=8, steps: int=70, seed: int=13):
    rng = np.random.default_rng(seed)
    side2 = side * side
    grid = np.stack(np.meshgrid(np.arange(side), np.arange(side), indexing="ij"), -1).reshape(-1,2)
    gd2 = cdist(grid.astype(float), grid.astype(float), "sqeuclidean")
    w = z[rng.choice(len(z), size=side2, replace=len(z)<side2)].copy()
    for iteration in range(steps):
        d = cdist(z, w, metric="sqeuclidean")
        bmu = np.argmin(d, axis=1)
        frac = iteration / max(1,steps-1)
        sigma = 0.65 + (side / 2.0 - .65) * (1.0 - frac)**1.6
        h = np.exp(-gd2[bmu] / (2 * sigma**2))
        new_w = (h.T @ z) / np.maximum(h.sum(axis=0)[:,None], 1e-10)
        w = new_w
    d = cdist(z, w, metric="sqeuclidean")
    bmu = np.argmin(d, axis=1)
    order = np.argsort(d, axis=1)
    topographic_error = float(np.mean(np.sum((grid[order[:,0]]-grid[order[:,1]])**2,axis=1)>2))
    qe = float(np.mean(np.sqrt(d[np.arange(len(z)),bmu])))
    return bmu, w, grid, {"quantization_error":qe,"topographic_error":topographic_error}


def node_profiles(x: np.ndarray, bmu: np.ndarray, n_nodes: int):
    mat = sparse.csr_matrix((np.ones(len(bmu)), (bmu, np.arange(len(bmu)))),
                             shape=(n_nodes, len(bmu)))
    count = np.asarray(mat.sum(axis=1)).ravel().astype(int)
    means = np.asarray(mat @ x, dtype=np.float64)/np.maximum(count[:,None],1)
    return count, means


def weighted_node_correlation(node_gene: np.ndarray,
                              node_region_fraction: np.ndarray,
                              weights: np.ndarray) -> np.ndarray:
    occupied = weights > 0
    if occupied.sum() < 3:
        return np.full(node_gene.shape[1], np.nan)
    x = node_gene[occupied]
    y = node_region_fraction[occupied]
    w = weights[occupied].astype(float)
    w /= w.sum()
    xc = x - w@x
    yc = y - w@y
    numerator = np.sum(w[:,None] * xc * yc[:,None], axis=0)
    xd = np.sqrt(np.sum(w[:,None] * xc**2,axis=0))
    yd = np.sqrt(np.sum(w * yc**2))
    return numerator / np.where(xd * yd > 1e-14, xd * yd, np.nan)


def annotation_markers(x: np.ndarray, genes: np.ndarray, bmu: np.ndarray,
                       native: np.ndarray, section: str, stage: str,
                       side: int, min_spots: int) -> tuple[pd.DataFrame,pd.DataFrame]:
    """Descriptive region-to-rest and SOM node-to-region scores for all genes."""
    n = len(x)
    eligible = np.flatnonzero((np.count_nonzero(x > 0, axis=0) >= min_spots)
                             & (x.var(axis=0) > 0))
    x = np.asarray(x[:,eligible], dtype=np.float64)
    symbols = genes[eligible]
    ranks = rankdata(x, axis=0, method="average")
    counts, node_mean = node_profiles(x, bmu, side*side)
    regions = sorted(set(native))
    node_data = []
    scores = []
    for region in regions:
        mask = native == region
        nt = int(mask.sum())
        nr = n - nt
        if nr < 1:
            continue
        region_node = np.bincount(bmu[mask],minlength=side*side)
        fraction = region_node / np.maximum(counts,1)
        rb = 2 * (ranks[mask].sum(axis=0) - nt*(nt+1)/2)/(nt*nr)-1
        det_t = np.count_nonzero(x[mask] > 0, axis=0)
        det_r = np.count_nonzero(x[~mask] > 0, axis=0)
        nodecorr = weighted_node_correlation(node_mean, fraction, counts)
        s = pd.DataFrame({
            "sample_id":section,"pcw_label":stage,"region_label":region,
            "gene_symbol":symbols,
            "n_region_spots":nt,"n_rest_spots":nr,
            "rank_biserial_region_vs_rest":rb,
            "som_node_anatomy_correlation":nodecorr,
            "detected_spots_region":det_t,
            "detected_spots_rest":det_r,
            "detection_fraction_difference":det_t/nt - det_r/nr,
        })
        s["rank_within_region_by_rbc"] = s["rank_biserial_region_vs_rest"].rank(method="min", ascending=False).astype(int)
        s["rank_within_region_by_som"] = s["som_node_anatomy_correlation"].rank(method="min", ascending=False, na_option="bottom").astype(int)
        # Both components need to be large for a high consensus ranking.
        s["combined_percentile"] = (.5*s["rank_biserial_region_vs_rest"].rank(pct=True,method="average")
                                    +.5*s["som_node_anatomy_correlation"].rank(pct=True,method="average"))
        s["joint_region_rank"] = s["combined_percentile"].rank(ascending=False, method="min",na_option="bottom").astype(int)
        scores.append(s)
        for k in range(side*side):
            node_data.append({"sample_id":section,"pcw_label":stage,
                "region_label":region,"node":k,"node_row":k//side,"node_col":k%side,
                "node_spots":int(counts[k]),"region_spots_node":int(region_node[k]),
                "fraction_region_node":float(fraction[k]),
                "fraction_spots_region":float(region_node[k]/nt)})
    return pd.concat(scores,ignore_index=True),pd.DataFrame(node_data)


def make_figures(accepted: pd.DataFrame,bmu: np.ndarray,side:int,
                 nodes:pd.DataFrame,section: str,out: Path):
    out.mkdir(exist_ok=True,parents=True)
    region = accepted.region_label.astype(str).to_numpy()
    labels = sorted(set(region))
    ints = pd.Categorical(region,categories=labels).codes
    fig, axes = plt.subplots(1,3,figsize=(15,6.5))
    pts = accepted[["spatial_x","spatial_y"]].to_numpy(float)
    cm = plt.get_cmap("tab20",len(labels))
    for i,(title,val) in enumerate([
        ("Native anatomical annotations",ints),
        ("SOM assignment (spot → neuron)",bmu),
        ("Node majority anatomical group",None),
    ]):
        ax=axes[i]
        if i<2:
            ax.scatter(pts[:,0],pts[:,1],c=val,s=21,cmap=cm if i==0 else "turbo",linewidths=0)
            ax.invert_yaxis();ax.set_aspect("equal");ax.set_xticks([]);ax.set_yticks([])
        else:
            for nr in range(side):
                for nc in range(side):
                    node=nr*side+nc
                    subset=region[bmu==node]
                    if len(subset):
                        winner=np.argmax(np.bincount(pd.Categorical(subset,categories=labels).codes,minlength=len(labels)))
                        face=cm(winner)
                    else:face="#eeeeee"
                    ax.add_patch(plt.Rectangle((nc,nr),.98,.98,facecolor=face,edgecolor="white"))
            ax.set_xlim(0,side);ax.set_ylim(side,0);ax.set_aspect("equal")
            ax.set_xticks([]);ax.set_yticks([])
        ax.set_title(title,fontsize=11)
    fig.suptitle(f"Early-heart Visium SOM | {section}")
    fig.legend(handles=[Patch(facecolor=cm(i),label=r) for i,r in enumerate(labels)],
               loc="lower center", ncol=4, fontsize=8, frameon=False,
               bbox_to_anchor=(0.5,.005))
    fig.tight_layout(rect=(0,.20,1,.965))
    fig.savefig(out/"som_anatomy_comparison.png",dpi=230,bbox_inches="tight")
    plt.close(fig)
    # All native anatomy groups, each displayed as a SOM node fractional occupancy map.
    regs=sorted(nodes.region_label.unique())
    cols=4
    nrow=int(np.ceil(len(regs)/cols))
    fig,axes=plt.subplots(nrow,cols,figsize=(12,3.0*nrow),squeeze=False)
    for i,r in enumerate(regs):
        ax=axes.flat[i]
        dat=nodes[nodes.region_label==r].sort_values("node")
        surface=dat.fraction_region_node.to_numpy().reshape(side,side)
        ax.imshow(surface,vmin=0,vmax=1,cmap="viridis")
        ax.set_xticks([]);ax.set_yticks([])
        ax.set_title(f"{r} (n={int(dat.region_spots_node.sum())})",fontsize=9)
    for ax in axes.flat[len(regs):]:ax.axis("off")
    fig.suptitle("SOM neuron composition by source anatomical region",fontsize=13)
    fig.tight_layout()
    fig.savefig(out/"som_all_anatomical_regions.png",dpi=200,bbox_inches="tight")
    plt.close(fig)


def plot_marker_summary(markers:pd.DataFrame, out:Path, top:int=10):
    groups=sorted(markers.region_label.unique())
    cols=3
    rows=int(np.ceil(len(groups)/cols))
    fig,axes=plt.subplots(rows,cols,figsize=(13,3.0*rows),squeeze=False)
    for k,region in enumerate(groups):
        ax=axes.flat[k]
        d=markers[(markers.region_label==region)
            &(markers.detected_spots_region>=min(3,int(markers[markers.region_label==region].n_region_spots.iloc[0])))
            &(markers.rank_biserial_region_vs_rest>0)
            &(markers.som_node_anatomy_correlation>0)]
        d=d.sort_values("joint_region_rank").head(top).iloc[::-1]
        ax.barh(d.gene_symbol, d.rank_biserial_region_vs_rest, color="#2965A5")
        ax.set_xlim(0,1)
        ax.set_title(region,fontsize=9)
        ax.tick_params(axis="y",labelsize=8)
        ax.tick_params(axis="x",labelsize=8)
    for ax in axes.flat[len(groups):]:ax.axis("off")
    fig.suptitle("Candidate anatomical marker genes ranked by SOM and region effects",fontsize=13)
    fig.tight_layout()
    fig.savefig(out/"som_region_gene_candidates.png",dpi=230,bbox_inches="tight")
    plt.close(fig)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source",required=True,type=Path,help="Approved UseCase1 review ZIP")
    ap.add_argument("--outdir",required=True,type=Path)
    ap.add_argument("--variable-genes",type=int,default=2500)
    ap.add_argument("--pcs",type=int,default=20)
    ap.add_argument("--side",type=int,default=8)
    ap.add_argument("--epochs",type=int,default=70)
    ap.add_argument("--seed",type=int,default=20261102)
    args=ap.parse_args()
    if not args.source.is_file():ap.error("Accepted review ZIP missing")
    if args.outdir.exists():ap.error("Output directory already exists")
    if args.side<3 or args.side>16 or args.epochs<20:ap.error("Invalid SOM size or epochs")
    spot,source=accepted_data(args.source)
    out=args.outdir.resolve();out.mkdir(parents=True)
    (out/"figures").mkdir()
    results=[];node_results=[];som_bmu=[];qc=[]
    for sid in SECTION_ORDER:
        s=spot[spot.sample_id==sid].reset_index(drop=True)
        rec=source[source.sample_id==sid].iloc[0]
        path=Path(rec.log_h5ad)
        if not path.is_file():raise FileNotFoundError(f"Original H5AD missing: {path}")
        values,genes,deltas,total_features=extract_whole_section(path,rec,s)
        z, selected, eligible, min_det = prepare_som_input(values,genes,args.variable_genes,args.pcs,args.seed)
        bmu,weights,grid,fit=train_som(z,side=args.side,steps=args.epochs,seed=args.seed)
        regions=s.region_label.to_numpy(str)
        mark,nodes=annotation_markers(values,genes,bmu,regions,sid,
                 EXPECTED_SECTIONS[sid]["pcw_label"],args.side,min_det)
        mark["gene_used_for_som"] = mark.gene_symbol.isin(set(genes[selected]))
        results.append(mark);node_results.append(nodes)
        som_bmu.append(pd.DataFrame({"sample_id":sid,
              "spatial_x":s.spatial_x,"spatial_y":s.spatial_y,
              "region_label":regions,"som_node":bmu,
              "som_row":bmu//args.side,"som_col":bmu%args.side}))
        fdir=out/"figures"/sid
        make_figures(s,bmu,args.side,nodes,sid,fdir)
        plot_marker_summary(mark,fdir)
        region_codes=pd.Categorical(regions)
        qc.append({"sample_id":sid,"donor":EXPECTED_SECTIONS[sid]["donor"],
          "n_spots":len(s),"n_anatomical_regions":len(region_codes.categories),
          "n_exact_unique_source_genes":len(genes),"n_source_feature_rows":total_features,
          "n_excluded_unresolvable_or_duplicate_symbols":int(total_features-len(genes)),
          "n_qualified_expressed_genes":len(eligible),
          "n_som_training_genes":len(selected),"n_pcs":z.shape[1],
          "som_side":args.side,"min_detected_for_gene_eligibility":min_det,
          "ami_som_nodes_vs_anatomy":float(adjusted_mutual_info_score(region_codes.codes,bmu)),
          "h5ad_path":str(path),"h5ad_sha256":sha256(path),
          "source_expression_reconciliation_max":float(max(deltas.values())),
          **fit})
        print(f"SECTION_PASS {sid} spots={len(s)} regions={len(region_codes.categories)} genes={len(genes)}",flush=True)
    full=pd.concat(results,ignore_index=True)
    full.to_csv(out/"region_gene_scores.tsv.gz",sep="\t",index=False,compression="gzip")
    nodes=pd.concat(node_results,ignore_index=True)
    nodes.to_csv(out/"som_node_anatomy_profiles.tsv",sep="\t",index=False)
    pd.concat(som_bmu,ignore_index=True).to_csv(out/"som_spot_assignments.tsv.gz",sep="\t",index=False,compression="gzip")
    qcdf=pd.DataFrame(qc);qcdf.to_csv(out/"section_quality.tsv",sep="\t",index=False)
    shortlist=(full[(full.rank_biserial_region_vs_rest>0)
           &(full.som_node_anatomy_correlation>0)
           &(full.detected_spots_region>=3)]
           .sort_values(["sample_id","region_label","joint_region_rank"])
           .groupby(["sample_id","region_label"]).head(25))
    shortlist.to_csv(out/"anatomical_top25_gene_candidates.tsv",sep="\t",index=False)
    focus=full[full.gene_symbol.isin(ANCHORS)]
    focus.to_csv(out/"anchors_and_usecase1_genes.tsv",sep="\t",index=False)
    summary={"status":"PASS","source_zip":str(args.source),
      "source_zip_sha256":sha256(args.source),"sections":qc,
      "som_design":"expression only; anatomy projected after SOM fitting",
      "regression_features":"z-scored top variable qualifying genes, PCA, batch SOM",
      "anatomy_scores":"nodewise weighted Pearson correlation plus independent rank-biserial region vs rest",
      "inference":"descriptive; no spatially naive permutation tests",
      "replication":"4PCW C104; two 5PCW sections from same donor C92"}
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    (out/"STATUS.txt").write_text("USECASE1_ANATOMICAL_SOM_STATUS=PASS\n")
    files=sorted(x for x in out.rglob("*") if x.is_file() and x.name!="SHA256SUMS.txt")
    (out/"SHA256SUMS.txt").write_text("".join(f"{sha256(p)}  {p.relative_to(out)}\n" for p in files))
    print("USECASE1_ANATOMICAL_SOM_STATUS=PASS\nOUTPUT="+str(out),flush=True)

if __name__=="__main__":main()
