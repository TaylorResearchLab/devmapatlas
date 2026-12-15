"""Compare ACC settings without changing the frozen 8x8 SOM or archived tests."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist

from acc_c104 import ATLAS_SHA, SOM_SHA, adjacency, group, replay

LOCKED = (0, 1, 2)


def sweep(frozen, prototypes, levels=(.25, .35, .50, .65, .80, 1.0), minimums=(5, 8, 10), locked=LOCKED):
    counts = np.bincount(frozen.som_node, minlength=64)
    labels_by_tile = {
        int(i): Counter(rows.region_label)
        for i, rows in frozen.groupby("som_node")
    }
    published, _, _ = group(prototypes, counts)
    original_majority = sum(max(labels.values()) for labels in labels_by_tile.values())
    output = []
    dist = cdist(prototypes, prototypes)
    edges = adjacency(8)
    for minimum in minimums:
        for quantile in levels:
            partition, cutoff, merges = group(
                prototypes, counts, minimum=minimum, quantile=quantile, protected=locked
            )
            if any((i,) not in partition for i in locked):
                raise ValueError("Protected tiles changed")
            if sorted(i for members in partition for i in members) != np.flatnonzero(counts).tolist():
                raise ValueError("Partition must preserve every occupied tile exactly once")
            groups = []
            for members in partition:
                labels = sum((labels_by_tile[i] for i in members), Counter())
                spots = sum(labels.values())
                groups.append(dict(tiles=list(members), spots=spots, anatomy=dict(labels)))
            owner = {i: k for k, g in enumerate(groups) for i in g["tiles"]}
            stopped = Counter()
            for k, g in enumerate(groups):
                if g["spots"] >= 5:
                    continue
                neighbors = {owner[v] for u, v in edges if owner[u] == k and owner[v] != k}
                neighbors |= {owner[u] for u, v in edges if owner[v] == k and owner[u] != k}
                allowed = [j for j in neighbors if not set(groups[j]["tiles"]) & set(locked)]
                if not allowed:
                    stopped["no_unlocked_edge_neighbor"] += 1
                elif all(dist[np.ix_(g["tiles"], groups[j]["tiles"])].max() > cutoff for j in allowed):
                    stopped["above_complete_linkage_cutoff"] += 1
                else:
                    raise ValueError("A sparse eligible merge remained")
            output.append(dict(
                minimum_trigger=minimum, quantile=quantile, distance_cutoff=cutoff,
                merge_steps=len(merges), groups=len(groups),
                combined_groups=sum(len(g["tiles"]) > 1 for g in groups),
                groups_under_5=sum(g["spots"] < 5 for g in groups),
                spots_in_groups_under_5=sum(g["spots"] for g in groups if g["spots"] < 5),
                singleton_spots=sum(g["spots"] == 1 for g in groups),
                largest_group_spots=max(g["spots"] for g in groups),
                largest_group_tiles=max(len(g["tiles"]) for g in groups),
                majority_label_spots_lost=original_majority - sum(max(g["anatomy"].values()) for g in groups),
                published_pairs_retained_exactly=sum(len(g)>1 and g in partition for g in published),
                stop_reasons=dict(stopped), memberships=groups, merges=merges,
            ))
    edge_distances = np.asarray([dist[u,v] for u,v in edges])
    pair = dict(
        tiles=[2,3], distance=float(dist[2,3]),
        fraction_edge_distances_at_or_below=float(np.mean(edge_distances <= dist[2,3])),
        neighbors={str(i): [
            dict(tile=j, spots=int(counts[j]), distance=float(dist[i,j]))
            for j in sorted((v if u == i else u for u,v in edges if i in (u,v)),
                            key=lambda j: (dist[i,j], j))
        ] for i in (2,3)},
        anatomy={str(i): dict(labels_by_tile[i]) for i in (2,3)},
    )
    return dict(section="C104", spots=len(frozen), protected_tiles=list(locked), focus_pair=pair,
                original_majority_label_spots=original_majority,
                atlas_sha256=ATLAS_SHA, assignments_sha256=SOM_SHA, conditions=output)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--atlas", type=Path, required=True)
    p.add_argument("--assignments", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    replayed = replay(a.atlas, a.assignments)
    result = dict(protected_012=sweep(*replayed),
                  exploratory_protected_01=sweep(*replayed, locked=(0,1)))
    a.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
