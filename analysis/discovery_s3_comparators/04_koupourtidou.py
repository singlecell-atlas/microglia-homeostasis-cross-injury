#!/usr/bin/env python3
"""discovery_s3_comparators / 04: Q8, the Koupourtidou et al. 2024 conflict (stage3_analysis_plan.md §4 Q8).
  derive     stab-wound signature ONLY from GSE226207 (3 dpi CTRL vs intact, edgeR QL): FDR < 0.05, log2FC > 1, top 100
             by log2FC, separately for astrocytes and microglia -> results/discovery_s3_comparators/koupourtidou_signature.tsv
             (frozen before any other dataset is scored with it)
  summarise  background-relative signature effects in every TBI test (v4, scored by discovery_s2_programs/01 with the
             signature as extra sets) and every ischaemic test (02_scores.R extra mode) -> koupourtidou_signature_effects.tsv
Usage: <python with pandas/scipy> 04_koupourtidou.py derive|summarise
"""
import os  # GLIA_* path variables (publication export)
import sys, numpy as np, pandas as pd
from scipy import stats
P = os.environ.get("GLIA_REPO_ROOT", "."); R3 = f'{P}/results/discovery_s3_comparators'
mode = sys.argv[1]
if mode == 'derive':
    G = pd.read_csv(f'{R3}/clean/gene_level.tsv.gz', sep='\t'); G = G[G.test == 'LAB_Ninkovic_GSE226207']
    rows = []
    for ct, tag in [('Astrocyte', 'koup_sw_astro'), ('Microglia', 'koup_sw_microglia')]:
        g = G[(G.celltype == ct) & (G.FDR < .05) & (G.logFC > 1)].sort_values('logFC', ascending=False).head(100)
        print(ct, 'signature genes:', len(g), '| first 15:', ', '.join(g.gene.head(15)))
        rows += [dict(programme=tag, gene=x, logFC_GSE226207=l, FDR_GSE226207=f) for x, l, f in zip(g.gene, g.logFC, g.FDR)]
    S = pd.DataFrame(rows); S.to_csv(f'{R3}/koupourtidou_signature_annotated.tsv', sep='\t', index=False)
    S[['programme', 'gene']].to_csv(f'{R3}/koupourtidou_signature.tsv', sep='\t', index=False)
elif mode == 'summarise':
    out = []
    for var in ['clean', 'clean_amb']:
        t = pd.read_csv(f'{P}/results/discovery_s2_programs/{var}/effects_koupourtidou_signature.tsv.gz', sep='\t'); t['category'] = 'TBI'
        s = pd.read_csv(f'{R3}/{var}/effects_koupourtidou_signature.tsv.gz', sep='\t'); s['category'] = np.where(s.lab.str.startswith('Ninkovic'), 'StabWound (source)', 'Ischaemia')
        x = pd.concat([t, s]); x['variant'] = var
        x['lo95'] = x.est - stats.t.ppf(.975, x.df) * x.se; x['hi95'] = x.est + stats.t.ppf(.975, x.df) * x.se
        out.append(x)
    X = pd.concat(out)
    want = (X.programme.eq('koup_sw_astro') & X.celltype.eq('Astrocyte')) | (X.programme.eq('koup_sw_microglia') & X.celltype.eq('Microglia'))
    X = X[want][['variant', 'category', 'lab', 'test', 'celltype', 'programme', 'n_genes', 'n_tbi', 'n_ctrl', 'est', 'se', 'df', 'lo95', 'hi95', 'p']]
    X.to_csv(f'{R3}/koupourtidou_signature_effects.tsv', sep='\t', index=False)
    print(X[X.variant == 'clean'].round(3).to_string(index=False))
    y = X[(X.variant == 'clean') & (X.test == 'GSE180862_FPI_24h') & (X.celltype == 'Astrocyte')]
    if len(y):
        r = y.iloc[0]; print(f"\nQ8 primary (Yang_UCLA GSE180862 24 h astrocytes): {r.est:.2f} [{r.lo95:.2f}, {r.hi95:.2f}] ->",
                             'DISAGREES with published absence' if r.lo95 > 0 else 'consistent with published absence (interval includes 0 or negative)')
