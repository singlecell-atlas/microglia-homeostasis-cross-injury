#!/usr/bin/env python3
"""discovery_s2_programs / 05 (POST HOC, hypothesis formed after inspecting temporal_profiles.tsv on 2026-11-27):
within-study change of programme effects between an early and a later time point, in the three studies with time courses.
Delta = effect(late) - effect(early); SE = sqrt(se_late^2 + se_early^2). GSE277487 and GSE271769 share controls across time
points, which makes this SE conservative (positive covariance ignored). Exploratory; needs independent confirmation."""
import os  # GLIA_* path variables (publication export)
import numpy as np, pandas as pd
from scipy import stats
P = os.environ.get("GLIA_REPO_ROOT", "."); R = f'{P}/results/discovery_s2_programs'
T = pd.read_csv(f'{R}/temporal_profiles.tsv', sep='\t')
PAIRS = [('GSE277487', 'GSE277487_severe_CCI_6h', 'GSE277487_severe_CCI_D2', 'Ji_Petretto', '6 h -> 2 d'),
         ('GSE271769', 'GSE271769_closed_skull_CCI_D1', 'GSE271769_closed_skull_CCI_D7', 'Ramchandran_MCW', '1 d -> 7 d'),
         ('GSE180862', 'GSE180862_FPI_24h', 'GSE180862_FPI_7d', 'Yang_UCLA', '24 h -> 7 d')]
rows = []
for st, a, b, lab, lbl in PAIRS:
    A = T[T.test == a].set_index(['celltype', 'programme']); B = T[T.test == b].set_index(['celltype', 'programme'])
    for k in A.index.intersection(B.index):
        d = B.loc[k, 'est'] - A.loc[k, 'est']; se = np.sqrt(B.loc[k, 'se']**2 + A.loc[k, 'se']**2)
        dfr = min(A.loc[k, 'df'], B.loc[k, 'df']); p = 2 * stats.t.sf(abs(d / se), dfr)
        rows.append(dict(study=st, lab=lab, contrast=lbl, celltype=k[0], programme=k[1], early=A.loc[k, 'est'], late=B.loc[k, 'est'], delta=d, se=se, df=dfr, p=p))
D = pd.DataFrame(rows); D.to_csv(f'{R}/temporal_switch_posthoc.tsv', sep='\t', index=False)
pd.set_option('display.width', 200)
x = D[(D.celltype == 'Microglia') & D.programme.isin(['nfkb_cytokine', 'ifn_type1', 'mhc2_antigen', 'dam_lipid', 'homeo_microglia', 'proliferation'])]
print(x.round(3).to_string(index=False))
