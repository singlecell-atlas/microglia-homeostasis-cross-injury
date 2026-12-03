#!/usr/bin/env python3
"""discovery_s2_programs / 02: cross-laboratory summary of programme effects (pre-specified, stage2_analysis_plan.md).
Primary family: the four acute laboratory-level tests. Per cell type x programme: DerSimonian-Laird random effects with the
Hartung-Knapp interval, I2, partial conjunction u = 2 on one-sided P values (as v4), BH across the family.
Usage: <python with pandas/scipy> 02_meta.py <variant> <family>
"""
import os  # GLIA_* path variables (publication export)
import sys, numpy as np, pandas as pd
from scipy import stats
P = os.environ.get("GLIA_REPO_ROOT", ".")
VAR, FAM = sys.argv[1], sys.argv[2]
OUT = f'{P}/results/discovery_s2_programs/{VAR}'
PRIMARY = {'LAB_Jha_Pitt': 'Jha_Pitt', 'LAB_Ji_Petretto': 'Ji_Petretto', 'GSE290150_CCI_24h': 'Dietrich_Miami', 'GSE180862_FPI_24h': 'Yang_UCLA'}


def bh(p):
    p = np.asarray(p, float); out = np.full(p.shape, np.nan); ok = ~np.isnan(p)
    if ok.sum():
        q = p[ok]; o = np.argsort(q); r = q[o] * ok.sum() / np.arange(1, ok.sum() + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]; tmp = np.empty_like(r); tmp[o] = np.minimum(r, 1); out[ok] = tmp
    return out


def dl(y, se):
    w = 1 / se**2; k = len(y); mu_f = np.sum(w * y) / np.sum(w); Q = np.sum(w * (y - mu_f)**2)
    tau2 = max(0, (Q - (k - 1)) / (np.sum(w) - np.sum(w**2) / np.sum(w))) if k > 1 else 0
    ws = 1 / (se**2 + tau2); mu = np.sum(ws * y) / np.sum(ws); se_mu = np.sqrt(1 / np.sum(ws))
    I2 = max(0, (Q - (k - 1)) / Q) * 100 if Q > 0 and k > 1 else 0
    if k > 1:
        hk = np.sqrt(np.sum(ws * (y - mu)**2) / ((k - 1) * np.sum(ws))); hk = max(hk, 1e-12)
        p_hk = 2 * stats.t.sf(abs(mu / hk), k - 1); lo, hi = mu - stats.t.ppf(.975, k - 1) * hk, mu + stats.t.ppf(.975, k - 1) * hk
    else:
        p_hk, lo, hi = np.nan, np.nan, np.nan
    return mu, se_mu, 2 * stats.norm.sf(abs(mu / se_mu)), p_hk, lo, hi, I2, tau2


def pc(pu, pdn, u=2):
    n = len(pu)
    if n < u: return np.nan, np.nan, np.nan, ''
    up = min(1, (n - u + 1) * np.sort(pu)[u - 1]); dn = min(1, (n - u + 1) * np.sort(pdn)[u - 1])
    return min(1, 2 * min(up, dn)), up, dn, ('up' if up < dn else 'down')


def summarise(E, est='est', se='se', p_up='p_up', p_down='p_down'):
    rows = []
    for (ct, prg), g in E.groupby(['celltype', 'programme']):
        g = g.dropna(subset=[est, se]); g = g[g[se] > 0]
        if len(g) < 2: continue
        mu, sm, pz, phk, lo, hi, I2, tau2 = dl(g[est].values, g[se].values)
        p2, up, dn, d = pc(g[p_up].values, g[p_down].values)
        nom = (g[p_up] < .05) if d == 'up' else (g[p_down] < .05)
        rows.append(dict(celltype=ct, programme=prg, n_labs=len(g), labs=','.join(g.lab), DL_est=mu, DL_se=sm, DL_p=pz, HK_p=phk,
                         HK_lo=lo, HK_hi=hi, I2=I2, tau2=tau2, pc2_p=p2, pc2_dir=d, n_labs_nominal_dir=int(nom.sum()),
                         n_labs_same_sign=int((np.sign(g[est]) == (1 if d == 'up' else -1)).sum()),
                         **{f'est_{l}': v for l, v in zip(g.lab, g[est])}, **{f'p_{l}': v for l, v in zip(g.lab, 2 * np.minimum(g[p_up], g[p_down]))}))
    S = pd.DataFrame(rows)
    if len(S):
        # curated: one family (all cell types x programmes); GO: BH within cell type (as pre-specified)
        S['pc2_fdr'] = bh(S.pc2_p) if FAM == 'curated' else S.groupby('celltype').pc2_p.transform(lambda x: pd.Series(bh(x.values), index=x.index))
        S['HK_fdr'] = bh(S.HK_p)
    return S


E = pd.read_csv(f'{OUT}/effects_{FAM}.tsv.gz', sep='\t')
E = E[E.test.isin(PRIMARY)].copy(); E['lab'] = E.test.map(PRIMARY)
S = summarise(E)
# sensitivities on the same tests: log(cells) and mt-fraction covariates (one-sided P from t with model df)
for tag in ['adj_cells', 'adj_mt']:
    e = E.copy(); t = e[f'est_{tag}'] / e[f'se_{tag}']; e['p_up_s'] = stats.t.sf(t, e[f'df_{tag}']); e['p_down_s'] = stats.t.cdf(t, e[f'df_{tag}'])
    s2 = summarise(e, est=f'est_{tag}', se=f'se_{tag}', p_up='p_up_s', p_down='p_down_s')[['celltype', 'programme', 'DL_est', 'pc2_p', 'pc2_dir', 'n_labs']]
    S = S.merge(s2.rename(columns={'DL_est': f'DL_est_{tag}', 'pc2_p': f'pc2_p_{tag}', 'pc2_dir': f'pc2_dir_{tag}', 'n_labs': f'n_labs_{tag}'}), on=['celltype', 'programme'], how='left')
S.to_csv(f'{OUT}/meta_{FAM}.tsv', sep='\t', index=False)
print(f'{VAR} {FAM}: {len(S)} cell type x programme summaries; pc2 FDR<0.05: {(S.pc2_fdr < .05).sum()}')
