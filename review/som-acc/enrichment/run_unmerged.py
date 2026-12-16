"""Build C104 q80 ranks for unmerged, unprotected SOM tiles."""
import argparse
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd
import scipy
from scipy.io import mmread

from original_c104_methods import INPUTS, SEED, coord_groups, rank, sha, support

STAGE_SHA = dict(zip(INPUTS, (
    "f528f556072dec66d2118c175be27667782c759089c664de8530e0232e2439a1",
    "e379511b3c096cd09662c7b8210e323be89e60adf97851cb8e2cc8f66cd79419",
    "72199e716b732e00f40f460c713454af9b95c997b248cafea5c215ece0d06933",
)))


Q80_SHA = "710ce1a8311c82bef4d92ac8b9a05284ab720b3fbaee46fcab83ab0c25ad359c"
EXPECTED_SUPPORT = {"G14":18, "G24":35, "G32":45, "G42":61, "G43":63}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for f in ("stage","manifest","out"):
        p.add_argument("--"+f, required=True, type=Path)
    a = p.parse_args()
    if any(sha(a.stage/k)!=v for k,v in STAGE_SHA.items()) or sha(a.manifest)!=Q80_SHA:
        raise ValueError("Stage or q80 manifest differs from the pinned inputs")
    m = json.loads(a.manifest.read_text())
    tiles = [g["tiles"] for g in m["groups"]]
    if (m["section"]!="C104" or m["edge_distance_quantile"]!=.8 or
        sorted(i for t in tiles for i in t)!=list(range(64)) or
        any([i] not in tiles for i in (0,1,2)) or
        sum(len(t)==2 for t in tiles)!=21 or any(len(t)>2 for t in tiles)):
        raise ValueError("Unexpected grouping")
    a.out.mkdir(parents=True,exist_ok=False)
    sp = pd.read_csv(a.stage/INPUTS[0],sep="\t")
    f = pd.read_csv(a.stage/INPUTS[1],sep="\t",keep_default_na=False)
    if any(sp.som_node.isin(g["tiles"]).sum()!=g["spots"] for g in m["groups"]):
        raise ValueError("Group spot counts do not match stage")
    coords=coord_groups(sp)
    pairs=list(zip(coords,sp.annotation_final))
    code={v:i for i,v in enumerate(sorted(set(pairs)))}
    sp["group"]=[code[v] for v in pairs]
    x=mmread(a.stage/INPUTS[2]).tocsr()
    good=f.symbol.ne("")&~f.symbol.duplicated(keep=False)&~f.mt&(x.getnnz(axis=1)>=5)
    y=x[good.to_numpy()].toarray()
    genes=f.loc[good,"symbol"].to_numpy()
    audit=dict(stage_sha256=STAGE_SHA,manifest_sha256=sha(a.manifest),scope="unmerged unprotected q80 tiles",
               software=dict(python=platform.python_version(),numpy=np.__version__,
                             pandas=pd.__version__,scipy=scipy.__version__),
               strata={i:dict(component=int(k),anatomy=l) for (k,l),i in code.items()},
               seed=SEED, permutations=5000, weight=1.0,
               comparator="other eligible SOM spots within the same author anatomy and spatial component; archived tiles 0 to 2 excluded",
               interpretation="descriptive expression rankings from the same section used to fit the SOM; pathway permutations do not test out-of-sample spatial replication",
               contrasts={})
    passing={}
    for g in m["groups"]:
        if len(g["tiles"])!=1 or g["tiles"][0] in (0,1,2): continue
        sp["arm"]=np.where(sp.som_node.isin(g["tiles"]),1,np.where(sp.som_node.isin([0,1,2]),-1,0))
        arm,full,common,strata=support(sp,[1],[0])
        fp,fn,cp,cn=(int((mask&which).sum()) for mask in (full,common) for which in (arm,~arm))
        usable=sum(s["shared_after_trim"] for s in strata)
        status="SUPPORTED" if min(cp,cn)>=5 and usable>=2 else "INSUFFICIENT_COMMON_SUPPORT"
        entry=dict(tiles=g["tiles"],plotted=g["spots"],full_pos=fp,full_neg=fn,common_pos=cp,
                   common_neg=cn,common_strata=usable,state=status,strata=strata)
        audit["contrasts"][g["id"]]=entry
        if status!="SUPPORTED": continue
        passing[g["id"]] = g["tiles"][0]
        try:
            both={tag:rank(sp,y,genes,arm,keep) for tag,keep in [("full",full),("common_support",common)]}
        except AssertionError:
            entry["state"]="RANK_DESIGN_FAILED"
            continue
        for tag,(r,meta) in both.items():
            entry[tag]=meta
            r.to_csv(a.out/(g["id"]+"__"+tag+".rnk.tsv.gz"),sep="\t",index=False,
                     compression={"method":"gzip","mtime":0})
    if len(audit["contrasts"]) != 19 or passing != EXPECTED_SUPPORT:
        raise ValueError(f"Unmerged support changed: {passing}")
    audit_file=a.out/"analysis_audit.json"
    def write_audit():
        audit_file.write_text(json.dumps(audit,indent=2)+"\n")
    write_audit()
    pd.DataFrame([dict(group=k,**{n:v for n,v in d.items() if n not in ("full","common_support","strata")})
                  for k,d in audit["contrasts"].items()]).to_csv(a.out/"contrast_support.tsv",sep="\t",index=False)


if __name__=="__main__":
    main()
