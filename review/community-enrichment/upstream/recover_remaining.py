from pathlib import Path
import sys, json
import pandas as pd
import gseapy
d=Path(sys.argv[1]); out=d/'results'
for rank in sorted(out.glob("*.rnk.tsv.gz")):
    con, tag=rank.name.removesuffix(".rnk.tsv.gz").split("__")
    dest=out/f"{con}__{tag}__REACTOME.tsv"
    if dest.exists():
        continue
    s=pd.read_csv(rank,sep="\t",float_precision="round_trip")
    print("Resume",con,tag,len(s),flush=True)
    g=gseapy.prerank(rnk=s,gene_sets=str(d/"c2.cp.reactome.v2025.1.Hs.symbols.gmt"),
                    outdir=None,ascending=None,no_plot=True,min_size=15,max_size=500,
                    permutation_num=5000,weight=1.,threads=4,seed=20261205)
    x=g.res2d.drop(columns=["Name"]).assign(contrast=con,variant=tag)
    x.to_csv(dest,sep="\t",index=False)
files=sorted(out.glob("*__REACTOME.tsv")); assert len(files)==8
all=pd.concat((pd.read_csv(path,sep="\t",float_precision="round_trip") for path in files),ignore_index=True)
assert len(all.groupby(["contrast","variant"]))==8 and not all.duplicated(["contrast","variant","Term"]).any()
all.to_csv(out/"SOM_nodes_Reactome_GSEA_all.tsv",sep="\t",index=False)
a=json.loads((out/"analysis_audit.json").read_text())
a["software"]["gseapy"]=gseapy.__version__
(out/"analysis_audit.json").write_text(json.dumps(a,indent=2)+"\n")
print("C104_SOM_PATHWAYS_PASS",flush=True)
