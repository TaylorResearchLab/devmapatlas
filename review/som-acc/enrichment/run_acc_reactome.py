"""Exploratory preranked Reactome GSEA for the C104 ACC q80 merged pairs."""
import argparse
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd
import scipy
from scipy.io import mmread

from original_c104_methods import GMT_SHA, INPUTS, QC, SEED, coord_groups, rank, sha, support

STAGE_SHA = dict(zip(INPUTS, (
    "f528f556072dec66d2118c175be27667782c759089c664de8530e0232e2439a1",
    "e379511b3c096cd09662c7b8210e323be89e60adf97851cb8e2cc8f66cd79419",
    "72199e716b732e00f40f460c713454af9b95c997b248cafea5c215ece0d06933",
)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for f in ("stage","gmt","manifest","out"):
        p.add_argument("--"+f, required=True, type=Path)
    p.add_argument("--rank-only", action="store_true")
    a = p.parse_args()
    if any(sha(a.stage/k)!=v for k,v in STAGE_SHA.items()) or sha(a.gmt)!=GMT_SHA:
        raise ValueError("Stage or Reactome GMT differs from the archived run")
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
    audit=dict(stage_sha256=STAGE_SHA,manifest_sha256=sha(a.manifest),gmt_sha256=GMT_SHA,
               software=dict(python=platform.python_version(),numpy=np.__version__,
                             pandas=pd.__version__,scipy=scipy.__version__),
               strata={i:dict(component=int(k),anatomy=l) for (k,l),i in code.items()},
               seed=SEED, permutations=5000, weight=1.0,
               comparator="other eligible SOM spots within the same author anatomy and spatial component; archived tiles 0–2 excluded",
               interpretation="descriptive expression rankings from the same section used to fit the SOM; pathway permutations do not test out-of-sample spatial replication",
               contrasts={})
    ranks={}
    for g in m["groups"]:
        if len(g["tiles"])!=2: continue
        sp["arm"]=np.where(sp.som_node.isin(g["tiles"]),1,np.where(sp.som_node.isin([0,1,2]),-1,0))
        arm,full,common,strata=support(sp,[1],[0])
        fp,fn,cp,cn=(int((mask&which).sum()) for mask in (full,common) for which in (arm,~arm))
        usable=sum(s["shared_after_trim"] for s in strata)
        status="SUPPORTED" if min(cp,cn)>=5 and usable>=2 else "INSUFFICIENT_COMMON_SUPPORT"
        entry=dict(tiles=g["tiles"],plotted=g["spots"],full_pos=fp,full_neg=fn,common_pos=cp,
                   common_neg=cn,common_strata=usable,state=status,strata=strata)
        audit["contrasts"][g["id"]]=entry
        if status!="SUPPORTED": continue
        try:
            both={tag:rank(sp,y,genes,arm,keep) for tag,keep in [("full",full),("common_support",common)]}
        except AssertionError:
            entry["state"]="RANK_DESIGN_FAILED"
            continue
        for tag,(r,meta) in both.items():
            ranks[(g["id"],tag)]=r
            entry[tag]=meta
            r.to_csv(a.out/(g["id"]+"__"+tag+".rnk.tsv.gz"),sep="\t",index=False,
                     compression={"method":"gzip","mtime":0})
    audit_file=a.out/"analysis_audit.json"
    def write_audit():
        audit_file.write_text(json.dumps(audit,indent=2)+"\n")
    write_audit()
    pd.DataFrame([dict(group=k,**{n:v for n,v in d.items() if n not in ("full","common_support","strata")})
                  for k,d in audit["contrasts"].items()]).to_csv(a.out/"contrast_support.tsv",sep="\t",index=False)
    if a.rank_only or not ranks: return
    import gseapy
    audit["software"]["gseapy"]=gseapy.__version__
    all_results=[]
    for (key,tag),r in ranks.items():
        print("RUN",key,tag,len(r),flush=True)
        result=gseapy.prerank(rnk=r,gene_sets=str(a.gmt),outdir=None,ascending=None,no_plot=True,
                             min_size=15,max_size=500,permutation_num=5000,weight=1.,threads=4,seed=SEED)
        table=result.res2d.drop(columns=["Name"]).assign(group=key,variant=tag)
        table.to_csv(a.out/(key+"__"+tag+"__REACTOME.tsv"),sep="\t",index=False)
        all_results.append(table)
    pd.concat(all_results,ignore_index=True).to_csv(a.out/"ACC_Reactome_GSEA_all.tsv",sep="\t",index=False)
    write_audit()


if __name__=="__main__":
    main()
