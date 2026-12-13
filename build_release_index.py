#!/usr/bin/env python3
"""Build the static look-up from the two public, versioned DevMap releases."""
import argparse
import csv
import json
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("chd","ncc","out"):
        p.add_argument("--"+key,required=True,type=Path)
    a=p.parse_args()
    index={}
    with a.chd.open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            g=r["approved_hgnc_symbol"].strip().upper()
            assert g and g not in index and r["hgnc_id"].startswith("HGNC:")
            index[g]={"hgnc":r["hgnc_id"]}
    assert len(index)==662
    with a.ncc.open() as f:
        modules=list(csv.reader(f,delimiter="\t"))
    assert len(modules)==8 and len({r[0] for r in modules})==8
    nn=set()
    for name,_,*genes in modules:
        for g in sorted(set(genes)):
            g=g.strip().upper()
            if g:
                index.setdefault(g,{}).setdefault("ncc",[]).append(name.replace("_"," "))
                nn.add(g)
    assert len(nn)==163 and sum(len(r.get("ncc",[])) for r in index.values())==196
    a.out.write_text("window.DEVMAP_RELEASES="+json.dumps(index,sort_keys=True,separators=(",",":"))+";\n")
if __name__=="__main__":
    main()
