# C104 SOM adjacency-constrained clustering (ACC)

This is a **display roll-up** of the frozen C104 4 PCW 8 × 8 spatial SOM. The 64 original tiles and their enrichment remain available; group IDs are display labels for this section only. The grouped map does not assign gene sets or transfer archived enrichment.

## Frozen inputs and replay

- Publisher input `Visium_4PCW_lognormalised.h5ad`, SHA-256 `ec0cc9309314708a71c5c316e8cb8495e7f7a9f22ee426cf26d36e201b1e8b64`.
- Frozen `PCW4_assignments.tsv.gz`, SHA-256 `49d57d8f949bd917ced39f4cca0d476efa0d4f177952196ae04683780c808a62`.
- The two upstream Python modules here are copies of the [pinned SOM workflow](https://github.com/TaylorResearchLab/CHD-Developmental-Visium/tree/b63353177da82a7235da299557ed0903a0cad063/UseCase1). The replay aligns the publisher section to the frozen records, checks anatomy and coordinates for input identity, and recovers the 20-PC prototypes using 2,500 variable genes, 70 epochs and seed 20261102. **All 413 assignments must match exactly** before any merging. Anatomy and tissue coordinates do not enter the merge criterion.
- Python 3.12.16, NumPy 2.5.5, SciPy 1.16.3, scikit-learn 1.7.2, pandas 2.3.3, h5py 3.15.1. Data files are inputs from the established workflow; the web artifact contains group memberships, aggregate anatomy and occupancies, and an audit, not expression matrices or raw coordinate tables.

## Rule and result

Use [contiguity-constrained clustering of SOM nodes](https://pure.hud.ac.uk/en/publications/interpreting-the-kohonen-self-organizing-feature-map-using-contig/) with complete linkage in the original prototype space. An eligible pair shares at least one grid edge and has at least one group below five spots. Merge the closest eligible pair if its maximum cross-group prototype distance is no greater than the 25th percentile of distances across occupied neighboring tiles in the original map. Resolve exact ties by tile ID. Stop when no pair qualifies. The support and distance cutoffs are display heuristics, not biological thresholds. The complete-linkage cutoff prevents long chains of dissimilar tiles from merging.

C104: 64 original tiles → 58 groups; 24 → 18 groups below five spots; six joined pairs. All six pairs remain joined at the 20th and 30th percentile cuts; the 30th percentile adds one other group merge. This is cut-sensitivity on the frozen map, not stability across independently fitted maps.

```sh
cd /path/to/devmapatlas
OPENBLAS_NUM_THREADS=1 python review/som-acc/acc_c104.py \
  --atlas /path/to/Visium_4PCW_lognormalised.h5ad \
  --assignments /path/to/PCW4_assignments.tsv.gz \
  --out docs/assets/c104-som-acc.json
(cd review/som-acc && python -m unittest -q test_acc_c104.py)
```

The source, distance rule, accepted merge steps and group rows are tracked alongside the site toggle. Use **Original 8 × 8** for the archived node-specific tests. A pooled hypothesis would require new rankings and a new test.
