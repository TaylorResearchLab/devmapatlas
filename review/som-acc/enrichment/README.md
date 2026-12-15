# C104 ACC Reactome GSEA

Exploratory gene-set summaries of the reviewed q80 pairs. The SOM, grouping, and rankings use the same heart section. Reactome gene-set permutations characterize the ranked list; these are not tests of replication across hearts. Retain all pathways, and read FDR as GSEApy's per-ranked-list estimate. Agreement between full and comparable rankings is a sensitivity check, not an independent replication.

Comparator: other C104 spots in the same author anatomy and spatial coordinate component, excluding original tiles 0–2. As in the archived C104 analysis, require at least five spots in each arm after restricting library-depth and detected-feature ranges to their common support, across at least two shared strata. Use the archived weighting (1), seed (20261205), 5,000 permutations and set size 15–500, with the same MSigDB 2025.1.Hs Reactome GMT and GSEApy 1.1.11. The script checks all staged inputs and the GMT by SHA-256. Spot rows and expression matrices are inputs, not distributed here.

```sh
cd /path/to/devmapatlas
OPENBLAS_NUM_THREADS=1 python review/som-acc/enrichment/run_acc_reactome.py \
  --stage /path/to/staged --gmt /path/to/c2.cp.reactome.v2025.1.Hs.symbols.gmt \
  --manifest docs/assets/c104-som-acc.json --out /path/to/new-output
```

After an interrupted run, stop the original job before using `resume_acc_reactome.py --gmt ... --out ...`. If interrupted during a write, inspect the output before resuming; validation will flag incomplete or invalid tables. A rank-only run can also be used to audit support without starting permutations. Keep archived tile results separate from these new contrasts.
