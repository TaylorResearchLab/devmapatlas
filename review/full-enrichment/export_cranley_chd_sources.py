"""Score released CHD gene sets in the frozen Cranley r6 community universe."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import scipy
from scipy.stats import false_discovery_control, hypergeom

def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def main():
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("communities","matrix","manifest","griffin","out"):
        p.add_argument("--"+field,required=True,type=Path)
    a=p.parse_args()
    g=json.loads(a.communities.read_text().split('id="cluster">',1)[1].split("</script>",1)[0])["groups"]
    groups={k:set(v["symbols"]) for k,v in g.items()}
    bg=set().union(*groups.values())
    if len(groups)!=136 or len(bg)!=13237 or sum(map(len,groups.values()))!=len(bg):
        raise ValueError("Invalid Cranley partition")
    matrix=read(a.matrix)
    source=read(a.manifest)
    names={r["source_id"]:r["display_name"] for r in source}
    if len(matrix)!=662 or len({r["gene"] for r in matrix})!=662 or len(names)!=14 or set(matrix[0])-{"hgnc_id","gene"}!=set(names):
        raise ValueError("Expected the 2026.09.08 release")
    sets={}
    for r in source:
        key=r["source_id"]
        if any(m[key] not in ("0","1") for m in matrix):
            raise ValueError(f"Invalid indicator in {key}")
        members={m["gene"] for m in matrix if m[key]=="1"}
        if len(members)!=int(r["expected_public_memberships"]):
            raise ValueError(f"Source count disagrees with released manifest: {key}")
        sets[key]=members
    gr=sets["griffin2023_table1_syndromic"]|sets["griffin2023_table1_isolated"]
    ref={r["canonical_symbol"] for r in read(a.griffin)}
    if (len(gr),len(gr&bg))!=(99,86) or gr!=ref:
        raise ValueError("Griffin 99 release and manuscript reference disagree")
    sets={"griffin99":gr,**sets}
    names["griffin99"]="Griffin 99 (final Table 1)"
    names["gencc_clingen_submitter_2026_08_10"]+=" (registry subset)"
    names["clingen_dosage_gene_2026_08_10"]+=" (registry subset)"
    covered={k:v&bg for k,v in sets.items()}
    results={}
    tests=[]
    for k,members in groups.items():
        rows=[]
        for key,source_genes in sets.items():
            testable=covered[key]
            hits=sorted(members & testable)
            expected=len(testable)*len(members)/len(bg)
            row={"id":key,"name":names[key],"hits":hits,"source":len(source_genes),"covered":len(testable),
                 "expected":expected,"fold":len(hits)/expected if expected else None,
                 "p":float(hypergeom.sf(len(hits)-1,len(bg),len(testable),len(members))) if expected else None,"q":None}
            rows.append(row)
            if expected:
                tests.append(row)
        results[k]=rows
    for row,q in zip(tests,false_discovery_control([r["p"] for r in tests],method="bh")):
        row["q"]=float(q)
    data={"n":len(bg),"tests":len(tests),"sets":len(sets),"groups":results,
          "source_release":"DevMap-CHD 2026.09.08",
          "method":"one-sided hypergeometric; BH across all testable source-set × community pairs",
          "scipy":scipy.__version__,
          "membership_sha256":hashlib.sha256(json.dumps({k:sorted(v) for k,v in groups.items()},sort_keys=True,separators=(",",":")).encode()).hexdigest(),
          "input_sha256":{name:sha(getattr(a,name)) for name in ("matrix","manifest","griffin")}}
    a.out.write_text("window.DEVMAP_CRANLEY_CHD_SOURCES="+json.dumps(data,separators=(",",":"),allow_nan=False)+";\n")
    print("test family:",len(tests),"source/graph coverage:",[(k,len(v),len(covered[k])) for k,v in sets.items()])
    print("number of significant pairs:",sum(r["q"]<=.05 for r in tests))

if __name__=="__main__":
    main()
