"""Replace the display manifest grouping with the reviewed protected q80 partition."""
import argparse
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sweep", required=True, type=Path)
    p.add_argument("--map", required=True, type=Path, help="Existing C104 display manifest to update")
    a = p.parse_args()
    s = json.loads(a.sweep.read_text())["protected_012"]
    j = json.loads(a.map.read_text())
    variants = [x for x in s["conditions"] if x["minimum_trigger"] == 5]
    c, = (x for x in variants if x["quantile"] == .8)
    groups = [dict(id=f"G{i}", **g) for i,g in enumerate(c["memberships"],1)]
    if (s["protected_tiles"] != [0,1,2] or s["spots"] != 413
        or sorted(i for g in groups for i in g["tiles"]) != list(range(64))
        or any([i] not in [g["tiles"] for g in groups] for i in (0,1,2))
        or sum(g["spots"] for g in groups) != 413):
        raise ValueError("Sweep does not match the C104 grid")
    j.update(edge_distance_quantile=.8, cutoff=c["distance_cutoff"],
             protected_tiles=s["protected_tiles"], merges=c["merges"], groups=groups,
             cutoff_sensitivity=[{k:x[k] for k in ("quantile","groups","groups_under_5","spots_in_groups_under_5")} for x in variants])
    a.map.write_text(json.dumps(j, indent=2)+"\n")


if __name__ == "__main__":
    main()
