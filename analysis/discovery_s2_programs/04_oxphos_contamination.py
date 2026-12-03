#!/usr/bin/env python3
"""discovery_s2_programs / 04: is the non-microglial OXPHOS (and glycolysis) shift explained by contamination?
Pre-specified falsification check (stage2_analysis_plan.md, Q2). For every primary acute laboratory test and cell type, the
sample-level OXPHOS score is regressed on the laboratory design plus one foreign-identity score (neuronal or microglial
identity measured in that cell type: an index of neuronal / microglial ambient or doublet content). The injury contrast with
and without the covariate is compared, then summarised across laboratories (DL + Hartung-Knapp)."""
import os  # GLIA_* path variables (publication export)
import numpy as np, pandas as pd
from scipy import stats
import importlib.util, sys
P = os.environ.get("GLIA_REPO_ROOT", "."); R = f'{P}/results/discovery_s2_programs'
spec = importlib.util.spec_from_file_location('m', f'{P}/analysis/discovery_s2_programs/02_meta.py')
PRIM = {'LAB_Jha_Pitt': 'Jha_Pitt', 'LAB_Ji_Petretto': 'Ji_Petretto', 'GSE290150_CCI_24h': 'Dietrich_Miami', 'GSE180862_FPI_24h': 'Yang_UCLA'}

def dl(y, se):
    w = 1 / se**2; k = len(y); mf = np.sum(w * y) / np.sum(w); Q = np.sum(w * (y - mf)**2)
    t2 = max(0, (Q - (k - 1)) / (np.sum(w) - np.sum(w**2) / np.sum(w))); ws = 1 / (se**2 + t2); mu = np.sum(ws * y) / np.sum(ws)
    hk = max(np.sqrt(np.sum(ws * (y - mu)**2) / ((k - 1) * np.sum(ws))), 1e-12); q = stats.t.ppf(.975, k - 1)
    return mu, mu - q * hk, mu + q * hk

rows = []
for v in ['clean', 'clean_amb']:
    SC = pd.read_csv(f'{R}/{v}/sample_scores_curated.tsv.gz', sep='\t'); SC = SC[SC.test.isin(PRIM)]
    for (test, ct), g in SC.groupby(['test', 'celltype']):
        W = g.pivot_table(index='pseudobulk_id', columns='programme', values='score')
        d = g.drop_duplicates('pseudobulk_id').set_index('pseudobulk_id').loc[W.index]
        grp = d.group.astype(str); tbi = (d.injury == 'TBI').astype(float)
        # design: group dummies (+ sex if it varies); contrast = mean of TBI groups - control
        Xg = pd.get_dummies(grp).astype(float); cols = list(Xg.columns)
        ctl = [c for c in cols if c in ('naive', 'ctrl', 'Control')]; tb = [c for c in cols if c not in ctl]
        con = np.array([(-1.0 if c in ctl else 1.0 / len(tb)) for c in cols])
        X = Xg.values
        if d.sex.nunique() > 1: X = np.column_stack([X, (d.sex == 'male').astype(float)]); con = np.append(con, 0)
        for prog in ['oxphos_nuclear', 'glycolysis']:
            if prog not in W: continue
            for cov in [None, 'ident_Neuron_pan', 'ident_Microglia', 'idx_mt_fraction']:
                if cov is not None and (cov not in W or cov == f'ident_{ct}'): continue
                XX = X if cov is None else np.column_stack([X, W[cov].values]); cc = con if cov is None else np.append(con, 0)
                y = W[prog].values; dfr = len(y) - XX.shape[1]
                if dfr < 2: continue
                XtXi = np.linalg.pinv(XX.T @ XX); b = XtXi @ XX.T @ y; s2 = np.sum((y - XX @ b)**2) / dfr
                rows.append(dict(variant=v, lab=PRIM[test], celltype=ct, programme=prog, covariate=cov or 'none', est=cc @ b, se=np.sqrt(s2 * cc @ XtXi @ cc), df=dfr))
E = pd.DataFrame(rows); E.to_csv(f'{R}/oxphos_contamination_adjustment_per_lab.tsv', sep='\t', index=False)
S = []
for k, g in E.groupby(['variant', 'celltype', 'programme', 'covariate']):
    if len(g) < 2: continue
    mu, lo, hi = dl(g.est.values, g.se.values)
    S.append(dict(zip(['variant', 'celltype', 'programme', 'covariate'], k), n_labs=len(g), DL_est=mu, HK_lo=lo, HK_hi=hi, n_same_sign=int((np.sign(g.est) == np.sign(mu)).sum())))
S = pd.DataFrame(S); S.to_csv(f'{R}/oxphos_contamination_adjustment_summary.tsv', sep='\t', index=False)
pd.set_option('display.width', 220)
print(S[S.celltype.isin(['Astrocyte', 'Endothelial', 'Oligodendrocyte', 'Pericyte', 'Neuron_pan', 'Microglia', 'OPC'])].round(2).to_string(index=False))
