#!/usr/bin/env python3
"""discovery_s3_comparators / 05: Q9 (identity loss vs acquisition in ischaemia), Q10 (temporal order, H1) and Q11 (assay, H3),
evaluated exactly against the criteria of docs/analysis_plans/stage3_analysis_plan.md §4.
Writes temporal_stroke.tsv, identity_q9.tsv, assay_q11.tsv and prints the verdicts.
Usage: <python with pandas/scipy> 05_questions.py
"""
import os  # GLIA_* path variables (publication export)
import numpy as np, pandas as pd
from scipy import stats
P = os.environ.get("GLIA_REPO_ROOT", "."); R3 = f'{P}/results/discovery_s3_comparators'
E = pd.read_csv(f'{R3}/clean/effects_curated.tsv.gz', sep='\t')
E['lo95'] = E.est - stats.t.ppf(.975, E.df) * E.se; E['hi95'] = E.est + stats.t.ppf(.975, E.df) * E.se
TP = ['nfkb_cytokine', 'ifn_type1', 'mhc2_antigen', 'dam_lipid', 'homeo_microglia', 'proliferation']

# ---- Q10 temporal (microglia) ----
T = E[(E.celltype == 'Microglia') & E.programme.isin(TP) & E.test.str.contains('Dong_GSE332910|LiP_GSE319066')].copy()
T['contrast'] = T.test.map(lambda t: {'LAB_Dong_GSE332910': '24h-sham', 'Dong_GSE332910_0h': '0h-sham', 'Dong_GSE332910_7d': '7d-sham', 'Dong_GSE332910_14d': '14d-sham',
                                      'Dong_GSE332910_7d_vs_24h': '7d-24h', 'LAB_LiP_GSE319066': '1d-sham', 'LiP_GSE319066_3d': '3d-sham', 'LiP_GSE319066_3d_vs_1d': '3d-1d'}.get(t, t))
T[['lab', 'contrast', 'programme', 'est', 'se', 'df', 'lo95', 'hi95', 'p']].sort_values(['lab', 'programme', 'contrast']).to_csv(f'{R3}/temporal_stroke.tsv', sep='\t', index=False)
print('Q10 microglial time contrasts (log2 vs matched genes):')
print(T.pivot_table(index=['lab', 'programme'], columns='contrast', values='est').round(2).to_string())
def get(lab_test, pg):
    r = T[(T.test == lab_test) & (T.programme == pg)]
    return r.iloc[0] if len(r) else None
verdict = []
for pg, pred in [('nfkb_cytokine', -1), ('ifn_type1', +1), ('mhc2_antigen', +1)]:
    for tst, lab in [('Dong_GSE332910_7d_vs_24h', 'Dong (7 d - 24 h)'), ('LiP_GSE319066_3d_vs_1d', 'LiP (3 d - 1 d)')]:
        r = get(tst, pg)
        if r is None: verdict.append(f'{lab} {pg}: not estimable'); continue
        sig = r.lo95 > 0 or r.hi95 < 0
        st = 'as predicted' if np.sign(r.est) == pred and sig else ('CONTRADICTS H1' if np.sign(r.est) == -pred and sig else ('same direction, CI includes 0' if np.sign(r.est) == pred else 'opposite direction, CI includes 0'))
        verdict.append(f'{lab} {pg}: {r.est:+.2f} [{r.lo95:+.2f}, {r.hi95:+.2f}] -> {st}')
print('\nQ10 verdicts (prediction: NF-kB falls, IFN and MHC-II rise from the first to the later time point):'); print('\n'.join(verdict))

# ---- Q9 identity in ischaemia: category summaries from 03 ----
C = pd.read_csv(f'{R3}/category_meta_regression.tsv', sep='\t')
HOMEO = {'Microglia': 'homeo_microglia', 'Astrocyte': 'homeo_astrocyte', 'Oligodendrocyte': 'homeo_oligodendrocyte', 'OPC': 'homeo_opc',
         'Endothelial': 'homeo_endothelial_bbb', 'Pericyte': 'homeo_pericyte', 'Neuron_pan': 'homeo_neuron_synaptic'}
own = C.apply(lambda r: r.programme in (HOMEO.get(r.celltype), 'ident_' + r.celltype), axis=1)
acq = (C.celltype.eq('Astrocyte') & C.programme.eq('reactive_astro_pan')) | (C.celltype.eq('Microglia') & C.programme.isin(['nfkb_cytokine', 'dam_lipid']))
cols = ['celltype', 'programme', 'tbi_mean', 'tbi_lo', 'tbi_hi', 'isc_mean', 'isc_lo', 'isc_hi', 'n_isc_same_sign', 'n_isc', 'delta', 'd_lo', 'd_hi',
        'isc_mean_scaled', 'isc_lo_scaled', 'isc_hi_scaled', 'delta_scaled', 'd_lo_scaled', 'd_hi_scaled']
q9 = C[own | acq][cols].sort_values(['celltype', 'programme']); q9.to_csv(f'{R3}/identity_q9.tsv', sep='\t', index=False)
print('\nQ9 identity / acquisition:'); print(q9.round(2).to_string(index=False))
a = C[(C.celltype == 'Astrocyte') & (C.programme == 'homeo_astrocyte')]
if len(a):
    a = a.iloc[0]; fals = a.isc_hi_scaled < 0
    print(f"Q9 falsification test (ischaemic astrocyte homeostatic programme, scaled): {a.isc_mean_scaled:+.2f} [{a.isc_lo_scaled:+.2f}, {a.isc_hi_scaled:+.2f}] ->",
          'FALSIFIES astrocyte part of H2 in ischaemia' if fals else 'does not falsify')

# ---- Q11 assay: microglial homeostatic effect per laboratory with assay ----
S2 = pd.read_csv(f'{P}/results/discovery_s2_programs/clean/effects_curated.tsv.gz', sep='\t')
TBI = {'LAB_Jha_Pitt': ('Jha_Pitt', 'scRNA', 'TBI'), 'LAB_Ji_Petretto': ('Ji_Petretto', 'snRNA', 'TBI'), 'GSE290150_CCI_24h': ('Dietrich_Miami', 'scRNA', 'TBI'), 'GSE180862_FPI_24h': ('Yang_UCLA', 'scRNA', 'TBI')}
ISC = {'LAB_Hao_GSE174574': ('Hao_GSE174574', 'scRNA', 'Ischaemia'), 'LAB_Lv_GSE245386': ('Lv_GSE245386', 'scRNA', 'Ischaemia'), 'LAB_Dong_GSE332910': ('Dong_GSE332910', 'snRNA', 'Ischaemia'),
       'LAB_ZhangW_GSE349751': ('ZhangW_GSE349751', 'scRNA', 'Ischaemia'), 'LAB_LiP_GSE319066': ('LiP_GSE319066', 'scRNA (BD)', 'Ischaemia')}
rows = []
for D, M in [(S2, TBI), (E, ISC)]:
    for t, (lab, assay, cat) in M.items():
        r = D[(D.test == t) & (D.celltype == 'Microglia') & (D.programme.isin(['homeo_microglia', 'ident_Microglia', 'nfkb_cytokine', 'dam_lipid']))]
        for _, x in r.iterrows(): rows.append(dict(category=cat, lab=lab, assay=assay, programme=x.programme, est=x.est, se=x.se, df=x.df))
Q = pd.DataFrame(rows); Q.to_csv(f'{R3}/assay_q11.tsv', sep='\t', index=False)
print('\nQ11 microglial effects by assay:'); print(Q.pivot_table(index=['category', 'assay', 'lab'], columns='programme', values='est').round(2).to_string())
