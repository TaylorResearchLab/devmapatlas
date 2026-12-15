"""Audit C104 q80 comparator support for unmerged, unprotected tiles."""
import argparse
import json
from pathlib import Path

import pandas as pd

from original_c104_methods import coord_groups, sha, support

SPOTS_SHA = "f528f556072dec66d2118c175be27667782c759089c664de8530e0232e2439a1"
Q80_SHA = "710ce1a8311c82bef4d92ac8b9a05284ab720b3fbaee46fcab83ab0c25ad359c"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--spots", type=Path, required=True)
    p.add_argument("--manifest", type=Path, required=True)
    a = p.parse_args()
    if sha(a.spots) != SPOTS_SHA or sha(a.manifest) != Q80_SHA:
        raise ValueError("Use the exact C104 stage and q80 display manifest")
    m = json.loads(a.manifest.read_text())
    sp = pd.read_csv(a.spots, sep="\t")
    pairs = list(zip(coord_groups(sp), sp.annotation_final))
    code = {v:i for i,v in enumerate(sorted(set(pairs)))}
    sp["group"] = [code[v] for v in pairs]
    rows = []
    for g in m["groups"]:
        if len(g["tiles"]) != 1 or g["tiles"][0] in (0,1,2):
            continue
        tile, = g["tiles"]
        sp["arm"] = 0
        sp.loc[sp.som_node.isin([0,1,2]), "arm"] = -1
        sp.loc[sp.som_node.eq(tile), "arm"] = 1
        assert sp.arm.eq(1).sum() == g["spots"]
        arm,full,common,strata = support(sp,[1],[0])
        fp,fn,cp,cn = (int((mask & side).sum()) for mask in (full,common) for side in (arm,~arm))
        ns = sum(x["shared_after_trim"] for x in strata)
        rows.append(dict(group=g["id"],tile=tile,plotted=g["spots"],full_pos=fp,full_neg=fn,
                         common_pos=cp,common_neg=cn,common_strata=ns,
                         support_pass=min(cp,cn)>=5 and ns>=2))
    print(pd.DataFrame(rows).to_csv(sep="\t",index=False),end="")


if __name__ == "__main__":
    main()
