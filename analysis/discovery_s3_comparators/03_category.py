#!/usr/bin/env python3
"""discovery_s3_comparators / 03: TBI vs focal ischaemia, programme level (Q6, Q7) and gene-level concordance.
Pre-specified in docs/analysis_plans/stage3_analysis_plan.md §3-4.
  programme level: per cell type x programme, DL/HK category means and the random-effects meta-regression
  Delta = ischaemia - TBI (method-of-moments tau2, Hartung-Knapp SE on k-2 df), BH over the curated family;
  sensitivities: leave-one-laboratory-out, scale-normalised effects, clean_amb, pre-specified laboratory exclusions.
  gene level: per cell type, category means of laboratory log2FC, their correlation, and sign agreement of the v4
  replicated responses against expression-matched non-replicated genes; gene-level Delta with BH within cell type.
Usage: <python with pandas/scipy> 03_category.py
"""
import os  # GLIA_* path variables (publication export)
import numpy as np, pandas as pd
from scipy import stats
P = os.environ.get("GLIA_REPO_ROOT", "."); R3 = f'{P}/results/discovery_s3_comparators'
TBI = {'LAB_Jha_Pitt': 'Jha_Pitt', 'LAB_Ji_Petretto': 'Ji_Petretto', 'GSE290150_CCI_24h': 'Dietrich_Miami', 'GSE180862_FPI_24h': 'Yang_UCLA'}
ISC = {'LAB_Hao_GSE174574': 'Hao_GSE174574', 'LAB_Lv_GSE245386': 'Lv_GSE245386', 'LAB_Dong_GSE332910': 'Dong_GSE332910',
       'LAB_ZhangW_GSE349751': 'ZhangW_GSE349751', 'LAB_LiP_GSE319066': 'LiP_GSE319066'}
CTS = ['Microglia', 'Astrocyte', 'Oligodendrocyte', 'OPC', 'Endothelial', 'Pericyte', 'Neuron_pan']
EXCL_SETS = {'excl_ZhangW': ['ZhangW_GSE349751'], 'excl_Dong': ['Dong_GSE332910'], 'excl_LiP': ['LiP_GSE319066'], 'tbi_excl_Ji': ['Ji_Petretto']}


def bh(p):
    p = np.asarray(p, float); out = np.full(p.shape, np.nan); ok = ~np.isnan(p)
    if ok.sum():
        q = p[ok]; o = np.argsort(q); r = q[o] * ok.sum() / np.arange(1, ok.sum() + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]; tmp = np.empty_like(r); tmp[o] = np.minimum(r, 1); out[ok] = tmp
    return out


def dl(y, se):
    """DL random effects + Hartung-Knapp (same as discovery_s2_programs/02_meta.py)."""
    w = 1 / se**2; k = len(y); mu_f = np.sum(w * y) / np.sum(w); Q = np.sum(w * (y - mu_f)**2)
    tau2 = max(0, (Q - (k - 1)) / (np.sum(w) - np.sum(w**2) / np.sum(w))) if k > 1 else 0
    ws = 1 / (se**2 + tau2); mu = np.sum(ws * y) / np.sum(ws)
    if k > 1:
        hk = max(np.sqrt(np.sum(ws * (y - mu)**2) / ((k - 1) * np.sum(ws))), 1e-12); tq = stats.t.ppf(.975, k - 1)
        return mu, mu - tq * hk, mu + tq * hk, 2 * stats.t.sf(abs(mu / hk), k - 1)
    return mu, np.nan, np.nan, np.nan


def metareg(y, se, x):
    """Random-effects meta-regression y ~ 1 + x; tau2 by the method of moments (DL extension); HK SE with k-2 df."""
    k = len(y); X = np.column_stack([np.ones(k), x]); v = se**2; W = np.diag(1 / v)
    if k < 4 or len(set(x)) < 2: return dict(delta=np.nan, d_lo=np.nan, d_hi=np.nan, d_p=np.nan, tau2=np.nan)
    XtWXi = np.linalg.inv(X.T @ W @ X); b = XtWXi @ X.T @ W @ y; QE = float((y - X @ b) @ W @ (y - X @ b))
    Pm = W - W @ X @ XtWXi @ X.T @ W; tau2 = max(0.0, (QE - (k - 2)) / np.trace(Pm))
    Ws = np.diag(1 / (v + tau2)); Vi = np.linalg.inv(X.T @ Ws @ X); bs = Vi @ X.T @ Ws @ y
    q = float((y - X @ bs) @ Ws @ (y - X @ bs)) / (k - 2); se_d = np.sqrt(max(q, 1e-12) * Vi[1, 1]); tq = stats.t.ppf(.975, k - 2)
    return dict(delta=bs[1], d_lo=bs[1] - tq * se_d, d_hi=bs[1] + tq * se_d, d_p=2 * stats.t.sf(abs(bs[1] / se_d), k - 2), tau2=tau2)


def load(var):
    t = pd.read_csv(f'{P}/results/discovery_s2_programs/{var}/effects_curated.tsv.gz', sep='\t'); t = t[t.test.isin(TBI)].copy(); t['lab'] = t.test.map(TBI); t['cat'] = 'TBI'
    s = pd.read_csv(f'{R3}/{var}/effects_curated.tsv.gz', sep='\t'); s = s[s.test.isin(ISC)].copy(); s['lab'] = s.test.map(ISC); s['cat'] = 'Ischaemia'
    E = pd.concat([t, s])[['lab', 'cat', 'celltype', 'programme', 'est', 'se']].dropna(); E = E[(E.se > 0) & E.celltype.isin(CTS)]
    # scale normalisation: each laboratory's effects divided by its RMS effect over all curated programme x cell type estimates
    rms = E.groupby('lab').est.apply(lambda x: np.sqrt(np.mean(x**2))); E['est_sc'] = E.est / E.lab.map(rms); E['se_sc'] = E.se / E.lab.map(rms)
    return E, rms


def compare(E, est='est', se='se', drop=()):
    rows = []
    for (ct, pg), g in E[~E.lab.isin(drop)].groupby(['celltype', 'programme']):
        gt, gs = g[g.cat == 'TBI'], g[g.cat == 'Ischaemia']
        if len(gt) < 2 or len(gs) < 2: continue
        mt = dl(gt[est].values, gt[se].values); ms = dl(gs[est].values, gs[se].values)
        mr = metareg(g[est].values, g[se].values, (g.cat == 'Ischaemia').astype(float).values)
        rows.append(dict(celltype=ct, programme=pg, n_tbi=len(gt), n_isc=len(gs), tbi_mean=mt[0], tbi_lo=mt[1], tbi_hi=mt[2], isc_mean=ms[0], isc_lo=ms[1], isc_hi=ms[2],
                         n_isc_same_sign=int((np.sign(gs[est]) == np.sign(ms[0])).sum()), n_tbi_same_sign=int((np.sign(gt[est]) == np.sign(mt[0])).sum()), **mr,
                         **{f'e_{l}': v for l, v in zip(g.lab, g[est])}))
    return pd.DataFrame(rows)


out = {}
for var in ['clean', 'clean_amb']:
    E, rms = load(var); rms.rename('rms_effect').to_csv(f'{R3}/lab_scale_{var}.tsv', sep='\t')
    C = compare(E); C['d_fdr'] = bh(C.d_p)
    C['shared'] = (np.sign(C.tbi_mean) == np.sign(C.isc_mean)) & ((C.tbi_lo > 0) | (C.tbi_hi < 0)) & ((C.isc_lo > 0) | (C.isc_hi < 0)) & (C.n_isc_same_sign >= np.minimum(3, C.n_isc))
    C['similar_within_0.5'] = (C.d_lo > -0.5) & (C.d_hi < 0.5)
    sc = compare(E, 'est_sc', 'se_sc')[['celltype', 'programme', 'delta', 'd_lo', 'd_hi', 'd_p', 'tbi_mean', 'tbi_lo', 'tbi_hi', 'isc_mean', 'isc_lo', 'isc_hi']]
    C = C.merge(sc.add_suffix('_scaled').rename(columns={'celltype_scaled': 'celltype', 'programme_scaled': 'programme'}), on=['celltype', 'programme'], how='left')
    labs = sorted(E.lab.unique()); loo = []
    for l in labs:
        x = compare(E, drop=(l,))[['celltype', 'programme', 'delta']].rename(columns={'delta': f'delta_drop_{l}'}); loo.append(x)
    for x in loo: C = C.merge(x, on=['celltype', 'programme'], how='left')
    lc = [c for c in C if c.startswith('delta_drop_')]
    C['loo_sign_stable'] = C.apply(lambda r: all(np.sign(r[c]) == np.sign(r.delta) for c in lc if pd.notna(r[c])), axis=1)
    for tag, dr in EXCL_SETS.items():
        x = compare(E, drop=tuple(dr))[['celltype', 'programme', 'delta', 'd_lo', 'd_hi']].rename(columns={'delta': f'delta_{tag}', 'd_lo': f'd_lo_{tag}', 'd_hi': f'd_hi_{tag}'})
        C = C.merge(x, on=['celltype', 'programme'], how='left')
    out[var] = C
C = out['clean'].merge(out['clean_amb'][['celltype', 'programme', 'delta', 'd_fdr', 'isc_mean', 'tbi_mean', 'shared']].rename(columns=lambda c: c if c in ('celltype', 'programme') else c + '_amb'), on=['celltype', 'programme'], how='left')
C['selective'] = (C.d_fdr < .05) & C.loo_sign_stable & (np.sign(C.delta_scaled) == np.sign(C.delta)) & (np.sign(C.delta_amb) == np.sign(C.delta))
C.sort_values('d_p').to_csv(f'{R3}/category_meta_regression.tsv', sep='\t', index=False)
print(f"programme summaries: {len(C)}; shared (clean): {int(C.shared.sum())}; shared in both variants: {int((C.shared & C.shared_amb).sum())}; "
      f"Delta FDR<0.05: {int((C.d_fdr < .05).sum())}; selective (all criteria): {int(C.selective.sum())}; similar within +-0.5: {int(C['similar_within_0.5'].sum())}")

# ---------------- gene level (secondary) ----------------
T = pd.read_csv(f'{P}/results/deg_v4/clean/lab_level.tsv.gz', sep='\t'); T = T[(T.analysis == 'primary') & T.celltype.isin(CTS)][['gene', 'logFC', 'SE', 'lab', 'celltype']]; T['cat'] = 'TBI'
G = pd.read_csv(f'{R3}/clean/gene_level.tsv.gz', sep='\t'); G = G[G.test.isin(ISC) & G.celltype.isin(CTS)][['gene', 'logFC', 'SE', 'lab', 'celltype']]; G['cat'] = 'Ischaemia'
A = pd.concat([T, G]); A = A[np.isfinite(A.SE) & (A.SE > 0)]
F = pd.read_csv(f'{P}/results/core_markers_v4/FINAL_markers_v4.tsv', sep='\t')[['celltype', 'gene', 'direction']]
grows, conc = [], []
for ct, g in A.groupby('celltype'):
    w = g.assign(w=1 / g.SE**2, wy=g.logFC / g.SE**2)
    m = w.groupby(['gene', 'cat']).agg(n=('lab', 'size'), sw=('w', 'sum'), swy=('wy', 'sum')).reset_index(); m['mean'] = m.swy / m.sw   # fixed-effect category means (concordance only)
    M = m.pivot(index='gene', columns='cat', values=['mean', 'n']); M.columns = [f'{a}_{b}' for a, b in M.columns]
    M = M[(M.n_TBI >= 3) & (M.n_Ischaemia >= 3)].dropna()
    if len(M) < 100: continue
    rep = F[F.celltype == ct].set_index('gene'); M['replicated'] = M.index.isin(rep.index)
    # expression-matched background: non-replicated genes in the same decile of |TBI mean|
    M['dec'] = pd.qcut(M.mean_TBI.abs().rank(method='first'), 10, labels=False)
    r = M[M.replicated]; agree = float((np.sign(r.mean_TBI) == np.sign(r.mean_Ischaemia)).mean()) if len(r) else np.nan
    bg = M[~M.replicated]; wdec = r.dec.value_counts(normalize=True)
    bga = float(sum(wdec.get(d, 0) * (np.sign(b.mean_TBI) == np.sign(b.mean_Ischaemia)).mean() for d, b in bg.groupby('dec'))) if len(r) else np.nan
    pb = stats.binomtest(int((np.sign(r.mean_TBI) == np.sign(r.mean_Ischaemia)).sum()), len(r), bga).pvalue if len(r) else np.nan
    conc.append(dict(celltype=ct, n_genes=len(M), spearman_all=stats.spearmanr(M.mean_TBI, M.mean_Ischaemia)[0], n_replicated=len(r),
                     replicated_sign_agreement=agree, matched_background_agreement=bga, binom_p=pb,
                     spearman_replicated=stats.spearmanr(r.mean_TBI, r.mean_Ischaemia)[0] if len(r) > 5 else np.nan))
    # gene-level Delta (random-effects meta-regression), genes with >=3 labs per category
    for gene, gg in g[g.gene.isin(M.index)].groupby('gene'):
        mr = metareg(gg.logFC.values, gg.SE.values, (gg.cat == 'Ischaemia').astype(float).values)
        grows.append(dict(celltype=ct, gene=gene, tbi_mean=M.at[gene, 'mean_TBI'], isc_mean=M.at[gene, 'mean_Ischaemia'], replicated=M.at[gene, 'replicated'], **mr))
GC = pd.DataFrame(conc); GC.to_csv(f'{R3}/gene_concordance.tsv', sep='\t', index=False); print(GC.round(3).to_string(index=False))
GD = pd.DataFrame(grows); GD['d_fdr'] = GD.groupby('celltype').d_p.transform(lambda x: pd.Series(bh(x.values), index=x.index))
GD.sort_values('d_p').to_csv(f'{R3}/gene_delta.tsv.gz', sep='\t', index=False)
print('gene-level Delta FDR<0.05 by cell type:'); print(GD[GD.d_fdr < .05].groupby('celltype').size().to_string())
