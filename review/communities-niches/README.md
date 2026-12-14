# Communities preview: Datasets and niches

A shared interface for organ pages, study search and a dataset's ages, sections, spot maps and available niche enrichment. The data sources use distinct semantics: Cranley and Lázár have native anatomical spot labels, prenatal skin has continuous niche weights, and Leshem D1 has spot annotations, not author-defined anatomical niches. Zhang limb maps use projected Gopee niche weights, not native Zhang niche labels. Unavailable analyses are not computed or imputed.

Build this private offline preview with existing frozen browser exports and two Lázár label-map PDFs. Supply inputs explicitly; this does not enable or change any atlas ingestion pipeline. Python 3.10+ and PyMuPDF are required.

```sh
python review/communities-niches/build.py \
  --heart ./inputs/heart.html --skin ./inputs/skin-browser \
  --lazar ./inputs/lazar-c1.pdf ./inputs/lazar-d1.pdf \
  --leshem ./inputs/leshem-d1-reviewed.json --out ./preview
```

Leshem JSON is optional and contains only the title and point triples plus an unused fourth value: `{"title":"…","points":[[x,y,"source annotation",null]]}`. Points come only from D1 tissue spots, retaining source annotations without mapping them to other studies. The published study identifies this specimen as 12 PCW.

If building on top of a copy of the current DevMap site, put that site's `index.html` and `assets/` in the output directory before running the build. The build will add a Communities entry to that local copy. Otherwise open `communities.html` directly. Neither private exports nor assembled HTML are part of this source directory. Do not deploy the offline output without reviewing redistribution and the intended release contents.

This first view is limited to dataset and niche browsing. Cluster navigation and gene pages are separate increments, not empty destinations.

## Split navigation

Run `split.py --heart ./inputs/heart.html --skin ./inputs/skin-browser --out ./preview` on a freshly built preview to separate Datasets from Communities. Use `--results-only` on a separate build for the public release candidate. That option retains section-level aggregates and enrichment, removes spot-level weights and coordinates from all dataset payloads, and keeps the separately computed gene UMAP and cluster membership. Do not copy the full preview over the public web root. No underlying source figures, exact spot weights, or raw data matrices should be served.

## Cranley Feature Explorer: all scored terms

Run `python review/communities-niches/build_features.py --heart ./inputs/heart.html --gmt ./inputs/c5.go.bp.v2026.1.Hs.symbols.gmt` (NumPy and SciPy required). Use the frozen heart atlas with the original stage-specific peak-niche assignments and the matching MSigDB release. Compare positive peak-specific genes in each niche and age with all eligible genes at that age, test the original 10–500 eligible-gene sets by the one-sided hypergeometric tail, and adjust by Benjamini–Hochberg within each niche and age. The builder stops if any previously published result fails replay. The browser shows all tested overlaps, including zero, with significance marked separately. It does not infer pathway activity.

The public index and lazy-loaded shards store aggregate counts and q-values only. The private heart HTML and the GMT are not bundled. Use a current browser with gzip stream support; no network request to another service is needed to run the checked-out site.

### Pathway expression and comparison

`build_pathway_expression.py --atlas /path/to/author-h5ads --gmt /path/to/c5.go.bp.v2026.1.Hs.symbols.gmt`
recreates the expression overlay for the existing Cranley UMAP. Obtain Cranley et al.'s normalized Visium H5ADs (4, 5, 7, 13 and 16 PCW FFPE)
from the [Developing Heart Cell Atlas](https://www.heartcellatlas.org/foetal.html) ([Cranley et al. 2026](https://doi.org/10.1038/s41586-026-11125-y)).
The published assets contain author-assigned niche-level counts of nonzero observations and doubled midranks of mean
normalized expression, aligned to the public UMAP's uniquely mapped gene symbols. They do not contain data for
individual spots, sample identifiers, reference images, niche weights, or the H5ADs. Means pool labeled in-tissue
spots, rather than providing equal section weights. Prefer within-age exploration; spot counts and assay differ by age.
Gray denotes genes not highlighted, which may include tested zeros or genes outside the selected sets. The per-set
detected-gene lists show how many spots had a nonzero value and are restricted to genes present on this gene map.

The expression score is 100 × Mann–Whitney U / (n × m), with midranks for ties, comparing the pathway genes'
mean normalized expression in that niche to all other measured UMAP genes in that same niche. The score is a
descriptive relative-expression effect size, not a p-value, match-adjusted test, measure of pathway activity, or
a test of specificity to that niche. The separate peak-specificity hypergeometric heatmap is unchanged.

Sets are derived from MSigDB Human v2026.1.Hs, C5 GO Biological Process; mapped to the Cranley UMAP
and restricted to the terms in Explore Features. Original sets © Broad Institute, Inc., Massachusetts Institute of
Technology, and Regents of the University of California, as described in the
[MSigDB terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp), under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See also Liberzon et al.,
[Bioinformatics 2011](https://doi.org/10.1093/bioinformatics/btr260).
