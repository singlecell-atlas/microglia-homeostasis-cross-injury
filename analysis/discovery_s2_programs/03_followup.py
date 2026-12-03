#!/usr/bin/env python3
"""discovery_s2_programs / 03: follow-up tables for Q1-Q5 (stage2_analysis_plan.md).
  a) foreign-identity matrix: identity programme of cell type X measured in cell type Y (contamination fingerprint)
  b) temporal profiles: programme effects in every stratum with its own controls (Q4, descriptive)
  c) within-animal coupling: residual correlations after removing the design (Q3, exploratory; Jha_Pitt, Ji_Petretto)
  d) unbiased GO screen: ranked consistent programmes per cell type, with a contamination flag (Q5, exploratory)
Usage: <python with pandas/scipy> 03_followup.py
"""
import os  # GLIA_* path variables (publication export)
import numpy as np, pandas as pd
from scipy import stats
P = os.environ.get("GLIA_REPO_ROOT", "."); R = f'{P}/results/discovery_s2_programs'
MAJOR = ['Microglia', 'Astrocyte', 'Oligodendrocyte', 'OPC', 'Endothelial', 'Pericyte', 'Neuron_pan']

# a) foreign identity (primary acute meta, clean and ambient-subtracted)
out = []
for v in ['clean', 'clean_amb']:
    S = pd.read_csv(f'{R}/{v}/meta_curated.tsv', sep='\t')
    S = S[S.programme.str.startswith('ident_') & S.celltype.isin(MAJOR)].copy()
    S['identity_of'] = S.programme.str.replace('ident_', ''); S['variant'] = v
    out.append(S[['variant', 'celltype', 'identity_of', 'DL_est', 'HK_lo', 'HK_hi', 'n_labs', 'n_labs_same_sign']])
F = pd.concat(out); F['own'] = F.celltype == F.identity_of
F.to_csv(f'{R}/foreign_identity_matrix.tsv', sep='\t', index=False)

# b) temporal profiles
E = pd.read_csv(f'{R}/clean/effects_curated.tsv.gz', sep='\t')
T = E[~E.test.str.startswith(('LAB_', 'SENS_'))].copy()
T['study'] = T.test.str.split('_').str[0]; T['timepoint'] = T.test.str.split('_').str[-1]
T = T[T.celltype.isin(MAJOR)]
T[['study', 'timepoint', 'test', 'lab', 'celltype', 'programme', 'n_tbi', 'n_ctrl', 'est', 'se', 'df', 'p']].to_csv(f'{R}/temporal_profiles.tsv', sep='\t', index=False)

# c) coupling within animals (residuals after the design: group + sex)
SC = pd.read_csv(f'{R}/clean/sample_scores_curated.tsv.gz', sep='\t')
SC = SC[SC.test.isin(['LAB_Jha_Pitt', 'LAB_Ji_Petretto']) & SC.celltype.isin(MAJOR)]
KEY = ['oxphos_nuclear', 'glycolysis', 'ribosomal_proteins', 'ribosome_biogenesis', 'nfkb_cytokine', 'ifn_type1', 'dam_lipid',
       'reactive_astro_pan', 'heat_shock', 'homeo_microglia', 'homeo_astrocyte', 'proliferation', 'idx_mt_fraction', 'idx_log_cells']
rows = []
for test, g in SC[SC.programme.isin(KEY + [p for p in SC.programme.unique() if p.startswith('ident_')])].groupby('test'):
    g = g.copy(); g['animal'] = g.pseudobulk_id.str.split('||', regex=False).str[0]
    g['key'] = g.celltype + ':' + g.programme
    W = g.pivot_table(index='animal', columns='key', values='score')
    design = g.drop_duplicates('animal').set_index('animal')[['group', 'sex']].loc[W.index]
    X = pd.get_dummies(design, drop_first=False).astype(float).values
    res = {}
    for c in W.columns:
        y = W[c].values; ok = ~np.isnan(y)
        if ok.sum() < X.shape[1] + 4: continue
        b, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None); r = np.full(len(y), np.nan); r[ok] = y[ok] - X[ok] @ b; res[c] = r
    Rz = pd.DataFrame(res, index=W.index)
    cols = list(Rz.columns)
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            a, b2 = Rz[cols[i]], Rz[cols[j]]; ok = a.notna() & b2.notna(); n = int(ok.sum())
            if n < 8: continue
            r, p = stats.pearsonr(a[ok], b2[ok]); dfree = n - X.shape[1]
            z = np.arctanh(r); se = 1 / np.sqrt(max(dfree - 1, 1)); lo, hi = np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)
            rows.append(dict(test=test, a=cols[i], b=cols[j], n_animals=n, resid_df=dfree, r=r, lo95=lo, hi95=hi, p=p,
                             same_celltype=cols[i].split(':')[0] == cols[j].split(':')[0]))
C = pd.DataFrame(rows); C.to_csv(f'{R}/coupling_residual_correlations.tsv', sep='\t', index=False)

# d) GO screen: consistent programmes (all labs same sign, HK interval excluding 0), contamination flag by set origin
G = pd.read_csv(f'{R}/clean/meta_go.tsv', sep='\t'); Ga = pd.read_csv(f'{R}/clean_amb/meta_go.tsv', sep='\t')
G = G.merge(Ga[['celltype', 'programme', 'DL_est', 'HK_lo', 'HK_hi', 'n_labs_same_sign']], on=['celltype', 'programme'], how='left', suffixes=('', '_amb'))
G['consistent'] = (G.n_labs_same_sign == G.n_labs) & (G.n_labs >= 3) & ((G.HK_lo > 0) | (G.HK_hi < 0))
G['consistent_amb'] = (G.n_labs_same_sign_amb == G.n_labs) & ((G.HK_lo_amb > 0) | (G.HK_hi_amb < 0)) & (np.sign(G.DL_est_amb) == np.sign(G.DL_est))
G[G.celltype.isin(MAJOR)].sort_values(['celltype', 'HK_p']).to_csv(f'{R}/go_screen_ranked.tsv', sep='\t', index=False)
print('foreign identity rows', len(F), '| temporal rows', len(T), '| coupling pairs', len(C), '| GO consistent', int(G.consistent.sum()), 'of', len(G))
print(G[G.consistent & G.consistent_amb].groupby('celltype').size())
