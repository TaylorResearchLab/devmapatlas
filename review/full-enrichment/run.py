"""DevMap enrichment: ranked GSEA and membership overrepresentation."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re

VERSION = "v1"
NCC = ("CARDIAC NCC","CRANIAL NCC","NCC CILIA SIGNALING","NCC EMT DELAMINATING",
       "NCC MIGRATION SYSTEMS","NCC MIGRATORY","NCC PREMIGRATORY","NPB WNT")
MSIG = {"hallmark":"h.all", "canonical":"c2.cp", "go-bp":"c5.go.bp"}
COLLECTIONS = (*MSIG, "devmap-chd", "devmap-ncc")


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write_json(p, obj):
    temp = p.with_suffix(p.suffix + ".tmp")
    temp.write_text(json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n")
    temp.replace(p)


def gmt(p):
    out = {}
    for i,line in enumerate(p.read_text(encoding="utf-8-sig").splitlines(),1):
        key,sep,rest = line.partition("\t")
        desc,sep2,genes = rest.partition("\t")
        if not key or not sep or not sep2 or key in out:
            raise ValueError(f"{p.name}:{i}: invalid or duplicate GMT term")
        out[key] = {g.strip() for g in genes.split("\t") if g.strip()}
    if not out or any(not v for v in out.values()):
        raise ValueError(f"{p.name}: empty gene set")
    return out


def library(a, collection):
    if collection in MSIG:
        path = a.msigdb_dir / f"{MSIG[collection]}.v{a.msigdb_version}.Hs.symbols.gmt"
        return gmt(path), path, 15
    if collection == "devmap-chd":
        path = a.chd
        with path.open(newline="") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        gs = {r["gene"].strip() for r in rows}
        if len(rows) != 662 or len(gs) != 662 or "" in gs:
            raise ValueError("Expected the 662-gene DevMap-CHD 2026.09.08 release")
        return {"DevMap-CHD (2026.09.08)":gs}, path, 5
    path = a.ncc_release_js
    wrapper = path.read_text().strip()
    if not wrapper.startswith("window.DEVMAP_RELEASES="):
        raise ValueError("Unexpected DevMap release format")
    memberships = json.loads(wrapper.removeprefix("window.DEVMAP_RELEASES=").removesuffix(";"))
    modules = {term:{g for g,r in memberships.items() if term in r.get("ncc",[])} for term in NCC}
    union = set().union(*modules.values())
    if len(union) != 163 or sum(map(len, modules.values())) != 196 or any(not v for v in modules.values()):
        raise ValueError("Expected the released DevMap-NCC eight modules and 163-gene union")
    return {"DevMap-NCC (all modules)":union, **modules}, path, 5


def ranked_rows(path):
    import numpy as np
    import pandas as pd
    cols = ["gene","adjusted_log_expression_difference"]
    rank = pd.read_csv(path, sep="\t", keep_default_na=False, float_precision="round_trip")
    if rank.columns.tolist() != cols or rank.empty:
        raise ValueError(f"Unexpected rank format: {path}")
    if (not rank.gene.map(lambda x: isinstance(x,str) and bool(x) and x==x.strip()).all()
        or rank.gene.duplicated().any() or not np.isfinite(rank.iloc[:,1]).all()
        or not rank.iloc[:,1].is_monotonic_decreasing or rank.iloc[:,1].nunique()<2):
        raise ValueError(f"Rank file must contain unique symbols and finite, ordered, nonconstant scores: {path}")
    return rank


def run_gsea(args, collection, sets, minimum, provenance):
    import gseapy
    import pandas as pd
    audit_path = args.ranks / "analysis_audit.json"
    support = json.loads(audit_path.read_text())
    if not support["contrasts"] or not all(re.fullmatch(r"[A-Za-z0-9_.-]+",g) for g in support["contrasts"]):
        raise ValueError("Missing or invalid contrast IDs")
    if gseapy.__version__ != "1.1.11":
        raise ValueError("Expected GSEApy 1.1.11")
    maximum = 1000 if collection == "devmap-chd" else 500
    for group,d in support["contrasts"].items():
        for variant in ("full","common_support"):
            target = args.out / f"{collection}__{group}__{variant}.json"
            status = d["state"]
            meta = dict(provenance, method="GSEApy prerank", version=gseapy.__version__,
                        permutations=args.permutations, seed=20261205, weight=1.0,
                        support_audit_sha256=digest(audit_path), minimum=minimum, maximum=maximum,
                        collection=collection, group=group, variant=variant)
            if status=="SUPPORTED":
                rank_path = args.ranks / f"{group}__{variant}.rnk.tsv.gz"
                meta["ranks_sha256"] = digest(rank_path)
            if target.exists():
                saved = json.loads(target.read_text())
                if saved["meta"] != meta:
                    raise ValueError(f"Existing panel has different inputs: {target}")
                continue
            if status!="SUPPORTED":
                write_json(target, dict(meta=meta,status=status,result=[],coverage={}))
                continue
            rank = ranked_rows(rank_path)
            if len(rank)!=d[variant]["n_genes"]:
                raise ValueError("Ranking size disagrees with its support audit")
            universe = set(rank.gene)
            eligible = {}
            coverage = {}
            for term,source in sets.items():
                covered = source & universe
                n = len(covered)
                state = ("NO_COVERAGE" if n==0 else "BELOW_MINIMUM" if n<minimum else
                         "ABOVE_MAXIMUM" if n>maximum else "FULL_RANK_OVERLAP" if n==len(universe) else "TESTED")
                if state=="TESTED":
                    eligible[term] = sorted(covered)
                coverage[term] = dict(source=len(source),covered=n,status=state)
            results = []
            if eligible:
                print("RUN",collection,group,variant,len(eligible),flush=True)
                obj = gseapy.prerank(rnk=rank,gene_sets=eligible,outdir=None,no_plot=True,ascending=None,
                                     min_size=minimum,max_size=maximum,permutation_num=args.permutations,
                                     weight=1.0,threads=args.threads,seed=20261205)
                table = obj.res2d.drop(columns=["Name"],errors="ignore")
                if set(table.Term)!=set(eligible) or table.Term.duplicated().any():
                    raise ValueError("GSEA output disagrees with audited eligible terms")
                results = [{k:(None if isinstance(v,float) and not math.isfinite(v) else v) for k,v in row.items()}
                           for row in table.to_dict(orient="records")]
            write_json(target,dict(meta=meta,status="TESTED" if eligible else "NO_ELIGIBLE_SETS",
                                   coverage=coverage,n_ranked=len(rank),result=results))


def run_ora(args, collection, sets, provenance):
    import numpy as np
    import scipy
    from scipy.stats import false_discovery_control, hypergeom
    plan = json.loads(args.membership.read_text())
    if not plan["groups"]:
        raise ValueError("No group rows")
    rows=[]; statuses={}
    for group,d in plan["groups"].items():
        status = d.get("state","SUPPORTED")
        if status!="SUPPORTED":
            statuses[group] = status
            continue
        tested = set(d["universe"])
        members = set(d["members"])
        if not tested or not members or not members<=tested:
            raise ValueError(f"{group}: require nonempty members inside explicit tested universe")
        statuses[group]="TESTED"
        N, n = len(tested), len(members)
        for key,gs in sets.items():
            covered=gs&tested
            hits=sorted(covered&members)
            K,k=len(covered),len(hits)
            expected=n*K/N
            rows.append(dict(group=group,term=key,n_universe=N,n_members=n,set_source=len(gs),
                             set_covered=K,overlap=k,genes=hits,expected=expected,
                             fold=k/expected if expected else None,
                             status="TESTED" if K else "NO_COVERAGE",
                             p=float(hypergeom.sf(k-1,N,K,n)) if K else None,q=None))
    valid=[row for row in rows if row["p"] is not None]
    if valid:
        qvalues=false_discovery_control(np.asarray([r["p"] for r in valid]),method="bh")
        for r,q in zip(valid,qvalues):
            r["q"]=float(q)
    meta=dict(provenance,method="one-sided hypergeometric",scipy=scipy.__version__,
              input_sha256=digest(args.membership),q_family="all tested group-term pairs in this collection")
    path=args.out/f"{collection}__ora.json"
    data=dict(meta=meta,statuses=statuses,result=rows)
    if path.exists() and json.loads(path.read_text())!=data:
        raise ValueError(f"Existing ORA output has different content: {path}")
    if not path.exists():
        write_json(path,data)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--ranks",type=Path)
    mode.add_argument("--membership",type=Path)
    p.add_argument("--msigdb-dir",type=Path)
    p.add_argument("--msigdb-version",default="2026.1")
    p.add_argument("--chd",type=Path)
    p.add_argument("--ncc-release-js",type=Path)
    p.add_argument("--collection",choices=COLLECTIONS,action="append")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--permutations",type=int,default=5000)
    a=p.parse_args()
    selected=list(dict.fromkeys(a.collection or COLLECTIONS))
    if a.threads<1 or a.permutations<1:
        p.error("threads and permutations must be positive")
    for needs,flag in ((any(x in MSIG for x in selected),"msigdb_dir"),
                        ("devmap-chd" in selected,"chd"),("devmap-ncc" in selected,"ncc_release_js")):
        if needs and getattr(a,flag) is None:
            p.error("--"+flag.replace("_","-")+" is required")
    a.out.mkdir(parents=True,exist_ok=True)
    inputs={c:library(a,c) for c in selected}
    for collection,(sets,path,minimum) in inputs.items():
        meta=dict(workflow=VERSION, collection=collection,library_sha256=digest(path),
                  library_file=path.name, terms_source=len(sets))
        if a.ranks:
            run_gsea(a,collection,sets,minimum,meta)
        else:
            run_ora(a,collection,sets,meta)


if __name__=="__main__":
    main()

