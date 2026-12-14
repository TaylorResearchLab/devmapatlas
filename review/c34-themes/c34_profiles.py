"""Plot a descriptive Cranley C34 pilot without filling missing contrasts."""
import argparse
from itertools import combinations
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import load_npz

GENES = ["CDCA5","ESCO2","SKA1","ZNF155","ZNF174","ZNF233","ZNF257","ZNF430","ZNF530","ZNF626"]
SCORE = "rank_biserial_target_vs_rest"

def main():
    p=argparse.ArgumentParser()
    for field in ("early","gv","membership","graph","out"):
        p.add_argument("--"+field,type=Path,required=True)
    a=p.parse_args()
    m=pd.read_csv(a.membership,sep="\t").set_index("gene",verify_integrity=True)
    assert len(m)==13237 and m.loc[GENES,"leiden_6"].eq(34).all()
    w=load_npz(a.graph); assert w.shape==(len(m),len(m)) and not (w-w.T).nnz
    pairs=[(g,h,float(w[m.index.get_loc(g),m.index.get_loc(h)])) for g,h in combinations(GENES,2)]
    s=pd.read_csv(a.early,sep="\t").rename(columns={"gene_symbol":"gene","region_label":"niche"})
    s=s[s.gene.isin(GENES)].copy()
    assert s.groupby("sample_id").donor_id.nunique().eq(1).all() and s.sample_id.nunique()==3
    assert not s.duplicated(["gene","niche","sample_id"]).any()
    sections=sorted(s.sample_id.unique(),key=lambda x: (x!="HCAHeartST13162332",x))
    assert sections==["HCAHeartST13162332","HCAHeartST11605167","HCAHeartST11605168"]
    assert s[s.sample_id.isin(sections[1:])].donor_id.nunique()==1
    s["stage"] = s["sample_id"].map(dict(zip(sections,[4,5,5])))
    all_niches=sorted(s.loc[s[SCORE].notna(),"niche"].unique())
    g=pd.read_csv(a.gv,sep="\t").set_index("gene",verify_integrity=True).reindex(GENES)
    before=s.loc[s.niche.eq("Great vessel")].pivot(index="gene",columns="sample_id",values=SCORE).reindex(GENES)
    for col,ss in [("pcw4",sections[:1]),("pcw5",sections[1:])]:
        overlap=pd.concat([g[col],before[ss].mean(axis=1)],axis=1).dropna()
        assert np.allclose(overlap.iloc[:,0],overlap.iloc[:,1],atol=1e-10)
    cmap=mpl.colormaps["RdBu_r"].copy();cmap.set_bad("#dedede")
    fig, axs=plt.subplots(1,3,figsize=(16,8),gridspec_kw={"width_ratios":[1.05,1.8,1.07]},layout="constrained")
    mm=[]
    for j,gs in enumerate([GENES[:3],GENES[3:]]):
        cols=pd.MultiIndex.from_product([sections,gs])
        mat=s.pivot(index="niche",columns=["sample_id","gene"],values=SCORE).reindex(index=all_niches,columns=cols)
        ax=axs[j]
        mm.append(ax.imshow(mat.values,aspect="auto",cmap=cmap,vmin=-.35,vmax=.35))
        ax.set_xticks(range(len(cols)),[g for _,g in cols],rotation=90,fontsize=8)
        ax.set_yticks(range(len(all_niches)),all_niches if j==0 else [],fontsize=8)
        for idx in [len(gs)-.5,2*len(gs)-.5]:ax.axvline(idx,color="white",lw=2)
        for i,name in enumerate(["4 PCW","5 PCW A","5 PCW B"]):
            ax.text((i+.5)/3,1.01,name,ha="center",va="bottom",transform=ax.transAxes,fontsize=9)
        ax.set_xlabel("Cohesion pair + SKA1" if j==0 else "Seven ZNF-prefixed genes")
    ax=axs[2]; mm.append(ax.imshow(g.values,aspect="auto",cmap=cmap,vmin=-.35,vmax=.35))
    ax.set_yticks(range(len(GENES)),GENES,fontsize=8)
    ax.set_xticks(range(5),["4","5","7","13","16 FFPE"],rotation=60)
    ax.set_title("Great vessel only",fontsize=11)
    ax.set_xlabel("PCW (section means)")
    fig.colorbar(mm[-1],ax=axs,location="bottom",shrink=.58,aspect=35,extend="both",
        label="Within-section niche vs rest · rank-biserial score · gray = not scored")
    fig.suptitle("Cranley C34 · exploratory niche-by-age profiles\n5 PCW A and B are sections from the same heart",fontsize=16)
    a.out.mkdir(parents=True,exist_ok=True)
    fig.savefig(a.out/"C34_niche_by_age.png",dpi=150)
    s[["gene","stage","sample_id","niche",SCORE]].to_csv(a.out/"C34_early_niche_scores.tsv",sep="\t",index=False)
    g.to_csv(a.out/"C34_great_vessel_scores.tsv",sep="\t")
    pd.DataFrame(pairs,columns=["gene_a","gene_b","graph_weight"]).to_csv(a.out/"C34_edges.tsv",sep="\t",index=False)
    print("PASS",len(s),len(all_niches),int((s[SCORE].notna()).sum()))

if __name__=="__main__":
    main()
