#!/usr/bin/env python3
"""Stage pinned C104 log RNA and SOM membership for descriptive Seurat scoring."""
import argparse
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite
from render_c104_histology_overlay_v1 import AXES, DOMAIN, check_som, load_atlas, strings

PANELS = {"early_mural": "RGS5 DES PDGFRB MCAM KCNJ8 CSPG4 ANPEP".split(),
          "contractile": "CALD1 TPM2 TAGLN CNN1 MYL9 SMTN".split()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("atlas", "membership", "som", "out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    frame,*_=load_atlas(a.atlas,a.membership)
    check_som(a.som,frame)
    som=pd.read_csv(a.som,sep="\t")
    frame=frame.merge(som[AXES+["som_node"]],on=AXES,validate="one_to_one",sort=False)
    frame["is_D02"]=frame.domain_id.eq(DOMAIN)
    frame["is_Great_vessel"]=frame.annotation_final.eq("Great vessel")
    frame["core_SOM"]=frame.som_node.isin([0,1,2]) & frame.is_Great_vessel
    with h5py.File(a.atlas,"r") as h:
        b=h["X"]
        assert b.attrs["encoding-type"]=="csr_matrix"
        m=sparse.csr_matrix((b["data"][:],b["indices"][:],b["indptr"][:]),shape=b.attrs["shape"])
        f=h["var/SYMBOL"]
        if isinstance(f,h5py.Group):
            code=f["codes"][:]
            sym=np.r_[f["categories"].asstr()[:],""][np.where(code < 0,len(f["categories"]),code)]
        else:
            sym=strings(f)
        depth=h["obs/total_counts"][:]
    assert len(sym)==m.shape[1] and len(frame)==m.shape[0]
    assert np.isfinite(m.data).all() and np.all(m.data>=0)
    assert np.isfinite(depth).all() and np.all(depth>0)
    frame["source_total_counts"]=depth
    frame["detected_features"]=np.asarray((m>0).sum(axis=1)).ravel()
    frame["id"]=[f"S{i+1}" for i in range(len(frame))]
    assert frame["core_SOM"].sum()==35 and frame.loc[frame.core_SOM,"is_D02"].all()
    sym=pd.Series(sym).str.strip().str.upper()
    mt=sym.str.startswith("MT-")
    detected=np.asarray((m>0).sum(axis=0)).ravel()
    audit=[]
    for panel, genes in PANELS.items():
        for gene in genes:
            indices=np.flatnonzero(sym.eq(gene))
            hit=int(indices[0]) if len(indices)==1 else None
            audit.append(dict(panel=panel,symbol=gene,feature_id=f"F{hit+1}" if hit is not None else "",
                              n_detected_section=detected[hit] if hit is not None else 0,
                              n_detected_Great_vessel=int((m[frame.is_Great_vessel.to_numpy(),hit]>0).sum()) if hit is not None else 0,
                              status="resolved" if hit is not None else "missing_or_ambiguous"))
    a.out.mkdir(parents=True,exist_ok=False)
    frame.to_csv(a.out/"spots.tsv",sep="\t",index=False,na_rep="")
    pd.DataFrame({"id":[f"F{i+1}" for i in range(len(sym))],"symbol":sym,"mt":mt,
                  "n_detected_section":detected}).to_csv(a.out/"features.tsv",sep="\t",index=False)
    pd.DataFrame(audit).to_csv(a.out/"marker_coverage.tsv",sep="\t",index=False)
    mmwrite(a.out/"publisher_lognormalized_features_by_spots.mtx",m.T.tocoo(),symmetry="general")
    print("C104_SOM_MURAL_PROGRAM_INPUTS_PASS")

if __name__=="__main__":
    main()
