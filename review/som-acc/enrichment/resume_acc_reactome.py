"""Resume C104 ACC GSEA from saved rank files after an interrupted run."""
import argparse
import json
from pathlib import Path

import gseapy
import pandas as pd

from original_c104_methods import GMT_SHA, SEED, sha

COLUMNS={"Term","ES","NES","NOM p-val","FDR q-val","group","variant"}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--gmt",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    audit_file=a.out/"analysis_audit.json"
    audit=json.loads(audit_file.read_text())
    if sha(a.gmt)!=GMT_SHA or audit["gmt_sha256"]!=GMT_SHA or audit["seed"]!=SEED:
        raise ValueError("Unexpected gene-set inputs")
    if gseapy.__version__!="1.1.11":
        raise ValueError("Expected GSEApy 1.1.11")
    tables=[]
    for key,d in audit["contrasts"].items():
        if d["state"]!="SUPPORTED": continue
        for tag in ("full","common_support"):
            base=a.out/f"{key}__{tag}"
            path=Path(str(base)+"__REACTOME.tsv")
            if path.exists():
                table=pd.read_csv(path,sep="\t")
                if table.empty or not COLUMNS.issubset(table) or set(table.group)!={key} or set(table.variant)!={tag}:
                    raise ValueError(f"Invalid existing output: {path}")
            else:
                ranks=pd.read_csv(str(base)+".rnk.tsv.gz",sep="\t",float_precision="round_trip")
                if len(ranks)!=d[tag]["n_genes"] or ranks.gene.duplicated().any():
                    raise ValueError(f"Invalid saved ranking: {base}")
                print("RUN",key,tag,len(ranks),flush=True)
                result=gseapy.prerank(rnk=ranks,gene_sets=str(a.gmt),outdir=None,ascending=None,no_plot=True,
                                      min_size=15,max_size=500,permutation_num=5000,weight=1.,threads=4,seed=SEED)
                table=result.res2d.drop(columns=["Name"]).assign(group=key,variant=tag)
                temp=path.with_suffix(".tmp")
                table.to_csv(temp,sep="\t",index=False)
                temp.replace(path)
            tables.append(table)
    merged=a.out/"ACC_Reactome_GSEA_all.tsv"
    temp=merged.with_suffix(".tmp")
    pd.concat(tables,ignore_index=True).to_csv(temp,sep="\t",index=False)
    temp.replace(merged)
    audit["software"]["gseapy"]=gseapy.__version__
    audit_file.write_text(json.dumps(audit,indent=2)+"\n")


if __name__=="__main__":
    main()
