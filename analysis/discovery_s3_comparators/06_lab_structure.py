#!/usr/bin/env python3
"""discovery_s3_comparators / 06 (EXPLORATORY, post hoc; not in the Stage 3 plan): what organises between-laboratory
similarity of genome-wide injury responses? Pairwise Spearman correlation of laboratory log2FC (all tested genes, >= 2000 shared)
per cell type, grouped by whether the two laboratories share injury category, assay (scRNA vs snRNA) and time window
(<= 1 d vs 3 d). Permutation of laboratory labels is not meaningful with 10 laboratories; pair counts are reported instead.
Writes lab_pair_correlations.tsv and lab_structure_summary.tsv."""
import os  # GLIA_* path variables (publication export)
import itertools, numpy as np, pandas as pd
P = os.environ.get("GLIA_REPO_ROOT", "."); R3 = f'{P}/results/discovery_s3_comparators'
INFO = {'Jha_Pitt': ('TBI', 'sc', 'early'), 'Ji_Petretto': ('TBI', 'sn', 'early'), 'Dietrich_Miami': ('TBI', 'sc', 'early'), 'Yang_UCLA': ('TBI', 'sc', 'early'),
        'Hao_GSE174574': ('Isch', 'sc', 'early'), 'Lv_GSE245386': ('Isch', 'sc', 'early'), 'Dong_GSE332910': ('Isch', 'sn', 'early'),
        'ZhangW_GSE349751': ('Isch', 'sc', '3d'), 'LiP_GSE319066': ('Isch', 'sc', 'early'), 'Ninkovic_GSE226207': ('Stab', 'sc', '3d')}
T = pd.read_csv(f'{P}/results/deg_v4/clean/lab_level.tsv.gz', sep='\t'); T = T[T.analysis == 'primary']
G = pd.read_csv(f'{R3}/clean/gene_level.tsv.gz', sep='\t'); G = G[G.test.str.startswith('LAB_')]
A = pd.concat([T[['gene', 'logFC', 'lab', 'celltype']], G[['gene', 'logFC', 'lab', 'celltype']]])
rows = []
for ct in ['Microglia', 'Astrocyte', 'Oligodendrocyte', 'Endothelial']:
    W = A[A.celltype == ct].pivot_table(index='gene', columns='lab', values='logFC')
    for a, b in itertools.combinations([l for l in W.columns if l in INFO], 2):
        x = W[[a, b]].dropna()
        if len(x) < 2000: continue
        ia, ib = INFO[a], INFO[b]
        rows.append(dict(celltype=ct, lab_a=a, lab_b=b, n_genes=len(x), rho=x[a].corr(x[b], method='spearman'),
                         same_category=ia[0] == ib[0], same_assay=ia[1] == ib[1], same_window=ia[2] == ib[2], tbi_isch=({ia[0], ib[0]} == {'TBI', 'Isch'})))
D = pd.DataFrame(rows); D.to_csv(f'{R3}/lab_pair_correlations.tsv', sep='\t', index=False)
out = []
for ct, g in D.groupby('celltype'):
    sc = g[g.same_assay & (g.lab_a.map(lambda l: INFO[l][1]) == 'sc')]
    early_sc = sc[sc.same_window & (sc.lab_a.map(lambda l: INFO[l][2]) == 'early')]
    out.append(dict(celltype=ct,
        scRNA_early_TBI_TBI=early_sc[early_sc.same_category & (early_sc.lab_a.map(lambda l: INFO[l][0]) == 'TBI')].rho.median(),
        scRNA_early_Isch_Isch=early_sc[early_sc.same_category & (early_sc.lab_a.map(lambda l: INFO[l][0]) == 'Isch')].rho.median(),
        scRNA_early_TBI_Isch=early_sc[early_sc.tbi_isch].rho.median(),
        sn_vs_sn=g[g.same_assay & (g.lab_a.map(lambda l: INFO[l][1]) == 'sn')].rho.median(),
        sn_vs_sc=g[~g.same_assay].rho.median(),
        stab3d_vs_isch3d=g[((g.lab_a == 'Ninkovic_GSE226207') & (g.lab_b == 'ZhangW_GSE349751')) | ((g.lab_b == 'Ninkovic_GSE226207') & (g.lab_a == 'ZhangW_GSE349751'))].rho.median(),
        stab3d_vs_early_sc=g[g.lab_a.eq('Ninkovic_GSE226207') ^ g.lab_b.eq('Ninkovic_GSE226207')][lambda d: ~(d.lab_a.isin(['ZhangW_GSE349751', 'Ji_Petretto', 'Dong_GSE332910']) | d.lab_b.isin(['ZhangW_GSE349751', 'Ji_Petretto', 'Dong_GSE332910']))].rho.median()))
S = pd.DataFrame(out); S.to_csv(f'{R3}/lab_structure_summary.tsv', sep='\t', index=False); print(S.round(2).to_string(index=False))
