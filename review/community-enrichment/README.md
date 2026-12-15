# DevMap community enrichment: independent code review

**Scope:** C104 cardiac spatial SOM and Reactome enrichment, with the Cranley gene UMAP/Leiden and MSigDB source scripts available as a separate review track. This branch is for review; the SOM enrichment panel is not deployed by this branch.

## Spot SOM: analysis versus display

- [SOM implementation](upstream/anatomical_som_v1.py) is the companion implementation. The viewer does **not** fit a new SOM. It consumes the frozen 4 PCW assignment artifact from the CHD reader: `PCW4_assignments.tsv.gz`, SHA-256 `49d57d8f949bd917ced39f4cca0d476efa0d4f177952196ae04683780c808a62`.
- [Staging code](upstream/stage_c104_som_mural_programs_v1.py) builds the keyed spot/features/matrix bundle from the publisher H5AD, D02 membership, and frozen SOM assignments. [Audit](upstream/analysis_audit.json) pins the three staged input hashes and the GMT release. [Contrast support](upstream/contrast_support.tsv) gives fitted spot counts for each arm and variant.
- [Exact ranking and enrichment script](upstream/c104_som_pathways_v1.py) produces covariate-adjusted rankings and Reactome prerank GSEA. The [resume script](upstream/recover_remaining.py) completed the archived run from frozen ranks and concatenated the eight result tables. With all inputs present, the main script can also run end to end into a new output directory. The archive is pinned rather than assuming a new replay will reproduce serialized bytes exactly.
- [Export code](export_c104_gsea.py) validates the result file and support checksums, keeps all **7,547** tested pathway rows, and emits the display data. [SOM renderer](../som/render_som.py) builds the section page; [browser code](../../docs/assets/c104-som-enrichment.js) selects the corresponding contrast when a mapped tile is clicked.
- Frozen grid nodes 0, 1, 2 contain 13, 14, and 8 great-vessel spots on the displayed map. The full adjusted comparisons fit 13, 12, and 8 spots, each against 80 reference spots in shared coordinate groups. The common-support counts are listed separately. Direct node 1 vs node 2 failed the common-support rule. STRING overrepresentation is a separate analysis; this proposed panel shows archived Reactome GSEA only.

## Reproduction

Use the input audit, not the JSON/HTML display, as the analysis contract. The source data and original GMT are obtained from their providers or the CHD reader staging workflow. This branch does not contain the count matrix, source coordinate table, or GMT.

```sh
python review/community-enrichment/upstream/c104_som_pathways_v1.py \
  --stage /path/to/staged --gmt /path/to/c2.cp.reactome.v2025.1.Hs.symbols.gmt \
  --out /path/to/new-run
python review/community-enrichment/export_c104_gsea.py /path/to/frozen-results docs/assets
python review/som/render_som.py /path/to/PCW4_assignments.tsv.gz docs/cranley-som.html
```

## Gene graph, Leiden and MSigDB

Review [niche-graph construction](upstream/rerun_atlas_niche_gene_graph_v1.py), [fingerprint clustering](upstream/cluster_atlas_gene_fingerprints_v1.py), the [Leiden sweep](upstream/sweep_atlas_fingerprint_leiden_v2.py), and the [MSigDB sweep](upstream/sweep_atlas_msigdb_v2.py) separately from the spot SOM. These are the Cranley reader workflow copies, not regenerated graph results. Confirm the exact website input-to-export mapping before treating the plotted website labels as independently reproduced. [Cranley browser output](../../docs/cranley-communities.html) is unchanged by this branch.

### Review focus

Check (1) frozen tile ID → contrast alignment, (2) support restriction and tested universe, (3) NES direction and GSEA FDR labels, and (4) whether the viewer reports archived results without conflating Reactome GSEA, STRING overrepresentation, or the gene Leiden/MSigDB tests.
