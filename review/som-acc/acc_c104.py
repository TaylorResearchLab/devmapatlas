"""C104 adjacency-constrained complete-linkage grouping on the frozen SOM."""
import argparse
from collections import Counter
from hashlib import file_digest
import json
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
import scipy
import sklearn

from anatomical_som_v1 import (
    align_h5ad_to_spots, exact_unique_symbols, prepare_som_input, read_matrix_x, train_som,
)

ATLAS_SHA = "ec0cc9309314708a71c5c316e8cb8495e7f7a9f22ee426cf26d36e201b1e8b64"
SOM_SHA = "49d57d8f949bd917ced39f4cca0d476efa0d4f177952196ae04683780c808a62"
SEED = 20261102

def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()

def adjacency(side):
    return [(u, v) for u in range(side**2) for v in (u+1, u+side)
            if v < side**2 and (v == u+side or u//side == v//side)]

def group(prototypes, counts, side=8, minimum=5, quantile=.25, protected=()):
    if prototypes.ndim != 2 or len(prototypes) != side**2 or len(counts) != side**2:
        raise ValueError("Prototype and occupancy dimensions do not match the grid")
    if not np.isfinite(prototypes).all() or np.any(counts < 0) or minimum < 1 or not 0 <= quantile <= 1:
        raise ValueError("Invalid prototypes, occupancy, or merge parameters")
    edges = [(u,v) for u,v in adjacency(side) if min(counts[u],counts[v]) > 0]
    protected = frozenset(protected)
    if any(i not in range(side**2) or counts[i] == 0 for i in protected):
        raise ValueError("Protected tiles must be occupied")
    dist = cdist(prototypes,prototypes)
    threshold = float(np.quantile([dist[u,v] for u,v in edges],quantile)) if edges else 0.
    groups = {int(i):(int(i),) for i in np.flatnonzero(counts)}
    totals = {i:int(counts[i]) for i in groups}
    owner = {i:i for i in groups}
    merges = []
    while True:
        candidates = set()
        for u,v in edges:
            a,b = sorted((owner[u],owner[v]))
            if a != b and a not in protected and b not in protected and min(totals[a],totals[b]) < minimum:
                candidates.add((a,b))
        scored = [(float(dist[np.ix_(groups[a],groups[b])].max()), a,b) for a,b in candidates]
        if not scored:
            break
        score,a,b = min(scored)
        if score > threshold:
            break
        members = sorted(groups[a]+groups[b])
        merges.append({"left":list(groups[a]),"right":list(groups[b]),"distance":score})
        groups[a] = tuple(members)
        del groups[b]
        totals[a] += totals.pop(b)
        for tile in members:
            owner[tile] = a
    return list(groups.values()),threshold,merges

def replay(atlas, assignments):
    if digest(atlas) != ATLAS_SHA or digest(assignments) != SOM_SHA:
        raise ValueError("Expected the pinned C104 H5AD and assignment file")
    frozen = pd.read_csv(assignments,sep="\t")
    if len(frozen) != 413 or set(frozen.sample_id) != {"HCAHeartST13162332"}:
        raise ValueError("Unexpected C104 spot list")
    fields = SimpleNamespace(sample_id="HCAHeartST13162332",sample_field="sample",
                             region_field="annotation_final",spatial_field="X_spatial")
    with h5py.File(atlas,"r") as h5:
        x = read_matrix_x(h5)
        rows,*_ = align_h5ad_to_spots(h5,fields,frozen,x.shape[0])
        symbols,unique = exact_unique_symbols(h5,"SYMBOL",x.shape[1])
        values = x[rows,:][:,np.flatnonzero(unique)].toarray().astype(np.float32)
    if not np.isfinite(values).all() or np.min(values) < 0:
        raise ValueError("Invalid normalized expression")
    pcs,*_ = prepare_som_input(values,symbols[unique],2500,20,SEED)
    assigned,proto,grid,_ = train_som(pcs,side=8,steps=70,seed=SEED)
    if not np.array_equal(frozen.som_node.to_numpy(),assigned):
        raise ValueError("Frozen 8x8 spot assignments did not reproduce exactly")
    if not np.array_equal(grid, np.asarray([(i//8,i%8) for i in range(64)])):
        raise ValueError("Unexpected SOM grid order")
    return frozen,proto

def run(atlas, assignments):
    frozen,proto = replay(atlas, assignments)
    counts = np.bincount(frozen.som_node,minlength=64)
    groups,cutoff,merges = group(proto,counts)
    lookup = {tile:g for g,members in enumerate(groups) for tile in members}
    if sorted(lookup) != np.flatnonzero(counts).tolist():
        raise ValueError("Grouped view lost original occupied nodes")
    comparison=[]
    for q in (.20,.25,.30):
        partition,distance,_ = group(proto,counts,quantile=q)
        n_small=sum(counts[list(g)].sum() < 5 for g in partition)
        comparison.append({"quantile":q,"cutoff":distance,"groups":len(partition),"groups_under_5":int(n_small),
                           "primary_merged_groups_retained":sum(len(g)>1 and g in partition for g in groups)})
    display=[]
    for i,members in enumerate(groups):
        labels=Counter(frozen.loc[frozen.som_node.isin(members),"region_label"])
        display.append({"id":"G"+str(i+1),"tiles":list(members),"spots":sum(labels.values()),
                        "anatomy":dict(sorted(labels.items(),key=lambda x:(-x[1],x[0])))})
    if sum(g["spots"] for g in display) != 413:
        raise ValueError("Grouped view did not conserve the C104 spot count")
    return {"section":"C104","grid":8,"min_spots_candidate":5,"distance":"euclidean on original 20-PC prototypes",
            "linkage":"complete","adjacency":"edge only","edge_distance_quantile":.25,"cutoff":cutoff,
            "original_assignments_reproduced":413,"h5ad_sha256":ATLAS_SHA,"som_sha256":SOM_SHA,"seed":SEED,
            "versions":{"numpy":np.__version__,"scipy":scipy.__version__,"scikit-learn":sklearn.__version__},
            "original_groups_under_5":int(np.sum((counts>0)&(counts<5))),"merges":merges,
            "cutoff_sensitivity":comparison,"groups":display}

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--atlas",type=Path,required=True)
    ap.add_argument("--assignments",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    a.out.write_text(json.dumps(run(a.atlas,a.assignments),indent=2)+"\n",encoding="utf-8")
