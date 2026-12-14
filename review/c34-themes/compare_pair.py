"""Cranley pairwise co-expression at three distinct spatial/assay scales.

For the graph-scale comparison, pass --frozen-features with the verified
fingerprint_coordinates.tsv and fingerprints.tsv.gz used to build the graph.
For an early profile check, pass --scores with the long output of c34_profiles.py.
Optionally repeat --visium PCW LOGNORMALIZED_H5AD for spot correlations.
Optionally pass --cells H5AD DONOR_COL CELL_TYPE_COL SYMBOL_COL for descriptive
single-cell or single-nucleus correlations within each donor and cell type.
Use a normalized, nonnegative expression layer in X. No tests treat individual
spots, cells, or niche features as independent biological replicates.
"""
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import spearmanr


def describe(p):
    n = len(p)
    rho = spearmanr(p.iloc[:, 0], p.iloc[:, 1]).statistic if n >= 3 and (p.nunique() > 1).all() else np.nan
    return dict(n=n, spearman_rho=rho, rms=np.sqrt(np.mean(np.square(p.iloc[:, 0] - p.iloc[:, 1]))) if n else np.nan)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--genes', nargs=2, default=['ESCO2', 'CDCA5'])
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--scores', type=Path, help='Long gene/stage/sample_id/niche C34 score TSV')
    group.add_argument('--frozen-features', type=Path, help='Verified frozen atlas fingerprint results directory')
    ap.add_argument('--visium', action='append', nargs=2, metavar=('PCW', 'H5AD'), default=[])
    ap.add_argument('--cells', nargs=4, metavar=('H5AD','DONOR_COL','CELL_TYPE_COL','SYMBOL_COL'))
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    if len(set(a.genes)) != 2:
        ap.error('Supply two different genes.')
    a.out.mkdir(parents=True, exist_ok=True)
    score = 'rank_biserial_target_vs_rest'
    graph_weights = None
    if a.frozen_features:
        meta = pd.read_csv(a.frozen_features/'fingerprint_coordinates.tsv', sep='\t')
        x = pd.read_csv(a.frozen_features/'fingerprints.tsv.gz', sep='\t').set_index('gene', verify_integrity=True)
        if x.columns.tolist() != meta.axis.tolist() or meta.axis.duplicated().any():
            raise ValueError('The feature matrix and coordinate metadata do not agree.')
        f = meta.loc[meta.kind.eq('whole')].copy()
        if len(f) != 230 or f.groupby('pcw').image.nunique().to_dict() != {4:1, 5:2, 7:10, 13:2, 16:2}:
            raise ValueError('Expected the 230 whole-niche axes from the 17-image Cranley graph.')
        index = pd.MultiIndex.from_frame(f[['pcw','sample','niche']], names=['stage','sample_id','niche'])
        pair = x.loc[a.genes, f.axis].T.set_axis(index)
        graph_weights = pd.Series(1/f.groupby('image').image.transform('size').to_numpy(), index=index)
        if pair.notna().groupby(level=[0,1]).nunique().gt(1).any().any():
            raise ValueError('Support must be constant across all niche coordinates of a section.')
    else:
        d = pd.read_csv(a.scores, sep='\t', usecols=['gene', 'stage', 'sample_id', 'niche', score])
        pair = d[d.gene.isin(a.genes)].pivot(index=['stage','sample_id','niche'], columns='gene', values=score).reindex(columns=a.genes)
    if not pair.index.is_unique or pair.dropna().empty:
        raise ValueError('No usable paired niche profiles, or duplicate feature keys.')
    if graph_weights is not None:
        shared = pair.dropna()
        stages = len(shared.index.get_level_values('stage').unique())
        d = shared.iloc[:,0] - shared.iloc[:,1]
        rms = np.sqrt(np.average(d**2, weights=graph_weights.loc[shared.index])) if stages >= 4 else np.nan
        pd.DataFrame([{'shared_features':len(shared), 'shared_sections':len(shared.droplevel('niche').index.unique()),
                       'shared_ages':stages, 'graph_weighted_rms':rms}]).to_csv(a.out/'graph_distance.tsv', sep='\t', index=False)
    pair.to_csv(a.out/'matched_niche_scores.tsv', sep='\t')
    results = []
    for (stage, sample), g in pair.groupby(level=[0,1], sort=False):
        g = g.droplevel([0, 1]).dropna()
        row = {'pcw':stage, 'sample':sample, **describe(g)}
        for gene in a.genes:
            row[f'{gene}_peak'] = g[gene].idxmax() if len(g) else ''
        row['same_sign'] = int((np.sign(g.iloc[:, 0]) == np.sign(g.iloc[:, 1])).sum())
        results.append(row)
    pd.DataFrame(results).to_csv(a.out/'niche_summary.tsv', sep='\t', index=False)
    age_rows = []
    for age, g in pair.groupby(level='stage', sort=False):
        g = g.dropna()
        if g.empty:
            age_rows.append({'pcw':age, 'n_paired_sections':0, **describe(g)})
            continue
        # Niche means use only sections where both genes were scored, so
        # one gene is never averaged over a different set of tissue sections.
        means = g.groupby(level='niche').mean()
        row = {'pcw':age, 'n_paired_sections':len(g.index.get_level_values('sample_id').unique()),
               **describe(means)}
        for gene in a.genes:
            row[f'{gene}_peak'] = means[gene].idxmax()
        age_rows.append(row)
    pd.DataFrame(age_rows).to_csv(a.out/'niche_by_pcw.tsv', sep='\t', index=False)
    spots = []
    for age, filename in a.visium:
        adata = ad.read_h5ad(filename, backed='r')
        try:
            index = [np.flatnonzero(adata.var['SYMBOL'].astype(str).eq(gene)) for gene in a.genes]
            if any(len(v) != 1 for v in index):
                raise ValueError(f'Symbol absent or ambiguous for PCW {age}')
            x = adata[:, [v[0] for v in index]].X
            x = x.toarray() if sparse.issparse(x) else np.asarray(x)
            values = pd.DataFrame(x, columns=a.genes, index=adata.obs_names)
            values['sample'] = adata.obs['sample']
            values['niche'] = adata.obs['annotation_final']
            values = values.loc[adata.obs['in_tissue'].astype(str).str.lower().isin(['true','1','1.0','yes'])]
            for sample, g in values.groupby('sample', observed=True):
                p = g[a.genes].dropna()
                detected = p.gt(0)
                rank = g[a.genes].rank()
                residual = rank - rank.groupby(g['niche'], observed=True).transform('mean')
                residual = residual.dropna()
                rho_adj = residual.corr().iloc[0,1] if len(residual) >= 3 else np.nan
                spots.append({'pcw':age, 'sample':sample, 'n_spots':len(p),
                              'spot_spearman_rho':describe(p)['spearman_rho'],
                              'n_niche_adjusted':len(residual), 'niche_centered_rank_r':rho_adj,
                              **{f'n_detected_{gene}':int(detected[gene].sum()) for gene in a.genes},
                              'n_both_detected':int(detected.all(axis=1).sum())})
        finally:
            adata.file.close()
    if spots:
        pd.DataFrame(spots).to_csv(a.out/'spot_summary.tsv', sep='\t', index=False)
    if a.cells:
        filename, donor, cell_type, symbol = a.cells
        cells = ad.read_h5ad(filename, backed='r')
        try:
            names = cells.var_names if symbol == 'index' else cells.var[symbol]
            index = [np.flatnonzero(np.asarray(names.astype(str)) == gene) for gene in a.genes]
            if any(len(v) != 1 for v in index):
                raise ValueError('Cell feature symbol absent or ambiguous.')
            positions = np.array([v[0] for v in index])
            order = np.argsort(positions)
            x = np.empty((cells.n_obs, 2), dtype=float)
            for start in range(0, cells.n_obs, 2048):
                stop = min(start + 2048, cells.n_obs)
                block = cells[start:stop, positions[order]].X
                x[start:stop] = (block.toarray() if sparse.issparse(block) else np.asarray(block))[:, np.argsort(order)]
            if not np.isfinite(x).all() or np.any(x < 0):
                raise ValueError('Cell expression X must be finite and nonnegative.')
            frame = pd.DataFrame(x, columns=a.genes, index=cells.obs_names)
            frame['donor'] = cells.obs[donor]
            frame['cell_type'] = cells.obs[cell_type]
            rows = []
            for (d, t), group in frame.groupby(['donor','cell_type'], observed=True):
                pair = group[a.genes]
                detected = pair.gt(0)
                # Require at least 20 assayed cells and five detections of
                # each transcript to avoid reporting exceptionally sparse ranks.
                qualified = len(pair) >= 20 and detected.sum().min() >= 5
                rows.append({'donor':d, 'cell_type':t, 'n_cells':len(pair),
                             'spearman_rho':describe(pair)['spearman_rho'] if qualified else np.nan,
                             **{f'n_detected_{g}':int(detected[g].sum()) for g in a.genes},
                             'n_both_detected':int(detected.all(axis=1).sum())})
            pd.DataFrame(rows).to_csv(a.out/'cell_summary.tsv', sep='\t', index=False)
        finally:
            cells.file.close()


if __name__ == '__main__':
    main()
