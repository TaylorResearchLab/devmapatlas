# C104 ACC sensitivity review

Replayed all 413 frozen memberships. Swept six complete-linkage cutoffs (25th to 100th percentile of the same 112 occupied grid-edge distances) and three sparse-group merge triggers (5, 8, and 10 spots). The main sweep locks 0, 1, and 2. An exploratory sweep locks only 0 and 1. Geometry, atlas labels and enrichment do not select merges.

| Distance percentile (5-spot trigger, 0–2 locked) | Merge steps | Final groups | Spots in groups below 5 | Singleton spots | Majority-label spot count decrease vs. original |
| --- | ---: | ---: | ---: | ---: | ---: |
| 25 | 6 | 58 | 43 | 5 | 2 |
| 50 | 14 | 50 | 21 | 3 | 3 |
| 65 | 17 | 47 | 14 | 2 | 3 |
| 80 | 21 | 43 | 5 | 1 | 4 |
| 100 | 24 | 40 | 0 | 0 | 5 |

Recommend the 80th percentile for review: it preserves the six published pairs, keeps 0–2 exactly intact, and reduces sparse occupancy from 43 to 5 without groups spanning more than two tiles. The most lenient cut eliminates sparse groups but admits much more distant prototypes (cutoff 23.86 vs 12.20 at the 80th percentile). Anatomy counts describe the outcome, not independent validation. The distance cutoff blocked all 18 remaining sparse groups at the original setting. Raising the size trigger alone did not remedy sparse occupancy.

Tile 3 contains two Great vessel spots and one Epicardium spot. Its neighbors, ranked by Euclidean prototype distance, are 11 (7.055), 2 (9.673), and 4 (12.322). At the 50th through 100th percentile with the five-spot rule, 3 pairs with 11 whether or not 2 is locked (nine spots: eight Great vessel, one Epicardium). No tested setting gives an exact 2+3 pair; they only join as part of a six-tile group under the most permissive exploratory setting. No enrichment was run for this sweep.

```sh
cd /path/to/devmapatlas
OPENBLAS_NUM_THREADS=1 python review/som-acc/sweep_c104.py \
  --atlas /path/to/Visium_4PCW_lognormalised.h5ad \
  --assignments /path/to/PCW4_assignments.tsv.gz \
  --out c104-acc-sweep.json
(cd review/som-acc && python -m unittest -q test_acc_c104.py)
```
