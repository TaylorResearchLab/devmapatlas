#!/usr/bin/env python3
"""Descriptive preranked Reactome analysis of the three frozen C104 SOM nodes."""
import argparse, hashlib, json, platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.io import mmread
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import cdist

GMT_SHA = "53b9b506bf3be87700cbb3cbbbb7a6faa847fbe62e65421541b14a2b763bab6b"
INPUTS = ["spots.tsv", "features.tsv", "publisher_lognormalized_features_by_spots.mtx"]
CONTRASTS = [
    ("node0_vs_other_GV", [0], [9]), ("node1_vs_other_GV", [1], [9]),
    ("node2_vs_other_GV", [2], [9]), ("node0_vs_nodes1and2", [0], [1,2]),
    ("node1_vs_node2", [1], [2]),
]
QC = ["source_total_counts", "detected_features"]
SEED = 20261205

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def coord_groups(spot):
    d=cdist(spot[["spatial_x","spatial_y"]],spot[["spatial_x","spatial_y"]])
    np.fill_diagonal(d,np.inf)
    pitch=np.median(d.min(axis=1))
    labels=[connected_components(csr_matrix(d<=pitch*f),directed=False)[1]+1
            for f in (1.25,1.35,1.45)]
    assert len(set(labels[1]))==7 and all(np.array_equal(labels[1],g) for g in labels)
    return labels[1]

def support(spots, pos, neg):
    a=spots.arm.isin(pos); b=spots.arm.isin(neg)
    both=sorted(set(spots.group[a]) & set(spots.group[b]))
    full=(a|b)&spots.group.isin(both)
    common=pd.Series(False,index=spots.index)
    strata=[]
    for k in both:
        z=spots.group.eq(k)
        x=spots.loc[z&a,QC]; y=spots.loc[z&b,QC]
        lo=np.maximum(x.min(),y.min()); hi=np.minimum(x.max(),y.max())
        v=spots.loc[z,QC]
        ok=(v.ge(lo)&v.le(hi)).all(axis=1)
        in_x=ok & a; in_y=ok & b
        usable=bool(in_x.any() and in_y.any())
        if usable:
            common.loc[v.index]=ok & (a|b)
        strata.append(dict(group=int(k),full_pos=len(x),full_neg=len(y),
                           trim_pos=int(in_x.sum()),trim_neg=int(in_y.sum()),shared_after_trim=usable))
    return a,full,common,strata

def rank(spots, y, genes, arm, keep):
    t=spots.loc[keep]; g=arm.loc[keep].to_numpy(dtype=float)
    nuis=np.column_stack([np.ones(len(t)),np.log1p(t[QC]),
                          pd.get_dummies(t.group,drop_first=True).to_numpy(dtype=float)])
    design=np.column_stack((nuis,g))
    assert np.linalg.matrix_rank(design)==design.shape[1] and len(t)>design.shape[1]
    z=y[:,keep.to_numpy()]
    take=(np.sum(z>0,axis=1)>=3)&(np.ptp(z,axis=1)>0)
    fit, *_=np.linalg.lstsq(design,z[take].T,rcond=None)
    beta=fit[-1]
    w=g-nuis@np.linalg.lstsq(nuis,g,rcond=None)[0]
    assert w@w>1e-8 and np.allclose(beta,z[take]@w/(w@w),rtol=0,atol=1e-10)
    out=pd.DataFrame({"gene":genes[take],"adjusted_log_expression_difference":beta})
    assert not out.gene.duplicated().any() and np.isfinite(beta).all()
    return out.sort_values(["adjusted_log_expression_difference","gene"],ascending=[False,True]), dict(
        n_genes=len(out),n_tied_scores=len(beta)-np.unique(beta).size,residual_df=len(t)-design.shape[1],
        arm_residual_sum_squares=float(w@w))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",type=Path,required=True); p.add_argument("--gmt",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True); p.add_argument("--rank-only",action="store_true")
    a=p.parse_args()
    assert sha(a.gmt)==GMT_SHA, "GMT does not match the fixed MSigDB release"
    a.out.mkdir(parents=True,exist_ok=False)
    dest=a.out/"STRING_lists";dest.mkdir()
    sp=pd.read_csv(a.stage/INPUTS[0],sep="\t"); f=pd.read_csv(a.stage/INPUTS[1],sep="\t",keep_default_na=False)
    assert sp.id.tolist()==[f"S{i+1}" for i in range(413)] and f.id.tolist()==[f"F{i+1}" for i in range(33538)]
    assert set(sp.donor)=={"C104"} and sp.is_Great_vessel.sum()==164
    sp["group"]=coord_groups(sp)
    x=mmread(a.stage/INPUTS[2]).tocsr()
    assert x.shape==(len(f),len(sp))
    x=x[:,sp.is_Great_vessel.to_numpy()]
    sp=sp.loc[sp.is_Great_vessel].reset_index(drop=True)
    sp["arm"]=sp.som_node.where(sp.som_node.isin([0,1,2]),9)
    assert sp.arm.value_counts().to_dict()=={9:129,1:14,0:13,2:8}
    good=f.symbol.ne("")&~f.symbol.duplicated(keep=False)&~f.mt&(x.getnnz(axis=1)>=5)
    y=x[good.to_numpy()].toarray(); genes=f.loc[good,"symbol"].to_numpy()
    audit={}; support_rows=[]; ranks={}
    for name,pos,neg in CONTRASTS:
        arm,full,common,strata=support(sp,pos,neg)
        fp,fn,cp,cn=int((full&arm).sum()),int((full&~arm).sum()),int((common&arm).sum()),int((common&~arm).sum())
        passes=min(cp,cn)>=5 and sum(x["shared_after_trim"] for x in strata)>=2
        audit[name]=dict(full_pos=fp,full_neg=fn,common_pos=cp,common_neg=cn,
                         state="SUPPORTED" if passes else "INSUFFICIENT_COMMON_SUPPORT",strata=strata)
        support_rows.append(dict(contrast=name,**{k:audit[name][k] for k in
            ["full_pos","full_neg","common_pos","common_neg","state"]}))
        if not passes: continue
        for tag, mask in [("full",full),("common_support",common)]:
            s,meta=rank(sp,y,genes,arm,mask)
            audit[name][tag]=meta
            s.to_csv(a.out/(name+"__"+tag+".rnk.tsv.gz"),sep="\t",index=False,
                     compression={"method":"gzip","mtime":0})
            ranks[(name,tag)]=s
            if tag=="full":
                for label,ss in [("UP",s[s.iloc[:,1]>0].head(150)),("DOWN",s[s.iloc[:,1]<0].tail(150).iloc[::-1]),("BACKGROUND",s.sort_values("gene"))]:
                    assert len(ss)>0 and (label=="BACKGROUND" or len(ss)==150)
                    (dest/f"{name}__{label}.txt").write_text("\n".join(ss.gene)+"\n")
    pd.DataFrame(support_rows).to_csv(a.out/"contrast_support.tsv",sep="\t",index=False)
    manifest=dict(input_sha256={f:sha(a.stage/f) for f in INPUTS},gmt_sha256=sha(a.gmt),
                  seed=SEED,permutations=5000,gsea_weight=1.0,software=dict(python=platform.python_version(),
                  numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__),contrasts=audit)
    (a.out/"analysis_audit.json").write_text(json.dumps(manifest,indent=2)+"\n")
    if a.rank_only: return
    import gseapy
    manifest["software"]["gseapy"]=gseapy.__version__
    all_results=[]
    for (name,tag),s in ranks.items():
        print("RUN",name,tag,len(s),flush=True)
        g=gseapy.prerank(rnk=s,gene_sets=str(a.gmt),outdir=None,ascending=None,
                no_plot=True,min_size=15,max_size=500,permutation_num=5000,
                weight=1.,threads=4,seed=SEED)
        x=g.res2d.drop(columns=["Name"]).assign(contrast=name,variant=tag)
        x.to_csv(a.out/(name+"__"+tag+"__REACTOME.tsv"),sep="\t",index=False)
        all_results.append(x)
    pd.concat(all_results,ignore_index=True).to_csv(a.out/"SOM_nodes_Reactome_GSEA_all.tsv",sep="\t",index=False)
    (a.out/"analysis_audit.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print("C104_SOM_PATHWAYS_PASS",flush=True)
if __name__=="__main__":
    main()
