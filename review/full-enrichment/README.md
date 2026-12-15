# DevMap enrichment

For each registered community or niche, preserve the tested gene universe and report all scores or an explicit coverage/support status. Use:
- **A ranked spatial contrast:** prereanked GSEA on adjusted gene scores (C104 ACC has matched full and comparable-spot ranks). Archive raw GSEApy columns; nominal permutation results reported as zero reflect Monte Carlo resolution. GSEA FDR is for the pathways within one ranked panel and library, not across all niches or libraries. For a single set such as DevMap-CHD, prioritize NES, the nominal permutation result and leading-edge genes; a within-panel q value is not atlas-wide evidence.
- **An unranked gene community:** upper-tail hypergeometric overrepresentation against the genes eligible for that community analysis. Use JSON of the form `{"groups":{"C1":{"universe":["A","B"],"members":["A"]},"C2":{"state":"INSUFFICIENT_COMMON_SUPPORT"}}}` with `--membership`. BH uses all testable group×term pairs within the library, including zero hits.

The default run covers MSigDB Hallmark, C2 canonical pathways and C5 GO Biological Process (human 2026.1); the complete DevMap-CHD 2026.09.08 release; and the DevMap-NCC union and eight modules from the pinned site release asset. Other MSigDB collections are outside this configured panel. Genes are intersected with the assessed universe. For GSEA use 15–500 covered genes per MSigDB set, 5–500 for NCC, and 5–1,000 for CHD to retain the complete set when coverage exceeds 500. Each term filtered by coverage gets an explicit status; unsupported contrasts get a panel record as well. The two C104 rankings are from the same section, so agreement is a sensitivity check.

## C104 q80 on Jenner
Use Python 3.11+, GSEApy 1.1.11, SciPy 1.17.1, Pandas 2.3.3, NumPy 2.4.3. Activate the existing analysis environment first. Use the provided input ZIP (`C104_ACC_q80_Jenner_inputs.zip`) or recreate its ranks with `review/som-acc/enrichment/run_acc_reactome.py --rank-only` using the archived checksummed inputs. The ZIP has 24 rank files, a support audit for all 21 groups and the public 662-gene DevMap-CHD table. The program reads the licensed GMTs in place; they are not bundled. GMT source and rank hashes are included in the output. 
   
Set `MSIGDB_DIR` to the directory containing `h.all.v2026.1.Hs.symbols.gmt`, `c2.cp.v2026.1.Hs.symbols.gmt` and `c5.go.bp.v2026.1.Hs.symbols.gmt`.

```sh
cd /path/to/devmapatlas
export OPENBLAS_NUM_THREADS=1
python review/full-enrichment/run.py \
  --ranks "$HOME/C104_ACC_q80_ranks" \
  --msigdb-dir "$MSIGDB_DIR" \
  --chd "$HOME/C104_ACC_q80_ranks/devmap-chd-2026.09.08.tsv" \
  --ncc-release-js docs/assets/releases.js \
  --out "$HOME/C104_ACC_q80_full_enrichment" --threads 4
```

Run once per output directory, or partition by `--collection` with distinct output directories if scheduling jobs. Reissuing the same command skips completed panels only when their inputs and parameters match. A full run writes 210 panels: 5 collections × 21 pairs × 2 rank variants. Of those, 90 explicitly record insufficient support and the rest are evaluated for pathway coverage. Existing original-tile enrichment is separate. Review outputs before publishing them. Future datasets need an explicit contrast manifest, harmonized tested symbols and a usable background before this runner is applied.
