#!/usr/bin/env python3
"""discovery_s4 / human / 02 (Addendum PT1 §3): GSE294775 human orbitofrontal cortex snRNA, chronic TBI 7 v control 7
(male; authors' labels). Microglia = authors' celltype_l2 'Micro-PVM' (primary); sensitivity = celltype_l3 'Microglial
cells' + 'Macrophages and Dendritic cells' separately when >= 10 nuclei per donor. Donor-level pseudobulk counts;
CPM >= 1 in >= 3 donors; log2(CPM+1); programme score = programme mean (human symbols = upper-case mouse symbols) minus
the 20-bin background (bins from control donors; curated genes excluded; >= 4 genes); two-group t and age-adjusted OLS.
Runs on gpu-03. Usage: 02_gse294775_chronic_tbi.py <dir>"""
import os  # GLIA_* path variables (publication export)
import sys
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
from scipy import stats
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, two_group, ci
D = sys.argv[1]; OUT = f"{P}/results/discovery_s4/stage4d"
meta = pd.read_csv(f"{D}/GSE294775_metadata.csv.gz", index_col=0)
bc = pd.read_csv(f"{D}/GSE294775_barcodes.tsv.gz", header=None)[0].values
ft = pd.read_csv(f"{D}/GSE294775_features.tsv.gz", sep="\t", header=None); genes = ft[1].values if ft.shape[1] > 1 else ft[0].values
X = scipy.io.mmread(f"{D}/GSE294775_matrix.mtx.gz").tocsr()
if X.shape[0] == len(genes) and X.shape[1] == len(bc): X = X.T.tocsr()
assert X.shape == (len(bc), len(genes)), (X.shape, len(bc), len(genes))
meta = meta.reindex(bc); print("nuclei with metadata", meta.celltype_l2.notna().sum(), "of", len(bc))
pr = pd.read_csv(f"{P}/analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
SETS = {r.programme: [g.upper() for g in r.genes.split(",")] for r in pr.itertuples() if not r.genes.startswith("PATTERN:")}; CUR = set(g for v in SETS.values() for g in v)
G = pd.Index([str(g).upper() for g in genes])


def run(mask, label):
    m = meta[mask]; idx = np.where(mask.values)[0]; donors = m["sample"].unique(); cnt = {}; nn = {}
    for d in donors:
        ii = idx[(m["sample"] == d).values]
        if len(ii) < 10: continue
        cnt[d] = np.asarray(X[ii].sum(0)).ravel(); nn[d] = len(ii)
    C = pd.DataFrame(cnt, index=G).groupby(level=0).sum(); dm = meta.drop_duplicates("sample").set_index("sample").loc[C.columns]
    cpm = C / C.sum() * 1e6; L = np.log2(cpm[(cpm >= 1).sum(1) >= 3] + 1); ctl = dm.index[dm.TBI == "CTR"]; inj = dm.index[dm.TBI == "TBI"]
    cm = L[ctl].mean(1); bins = pd.qcut(cm.rank(method="first"), 20, labels=False); pool = ~L.index.isin(CUR); bm = {b: L[pool & (bins.values == b)].mean() for b in range(20)}
    rows = []
    for k, v in SETS.items():
        g = [x for x in v if x in L.index]
        if len(g) < 4: continue
        w = bins.loc[g].value_counts(normalize=True); s = L.loc[g].mean() - sum(w[b] * bm[b] for b in w.index)
        e = two_group(s[inj], s[ctl]); lo, hi = ci(*e)
        y = s[list(inj) + list(ctl)].values; Xd = np.column_stack([np.ones(len(y)), [1] * len(inj) + [0] * len(ctl), dm.loc[list(inj) + list(ctl), "AOD"].astype(float).values])
        b = np.linalg.lstsq(Xd, y, rcond=None)[0]; s2 = ((y - Xd @ b) ** 2).sum() / (len(y) - 3); se = np.sqrt(s2 * np.linalg.inv(Xd.T @ Xd)[1, 1]); t = stats.t.ppf(.975, len(y) - 3)
        r = dict(analysis=label, programme=k, n_genes=len(g), est=e[0], lo=lo, hi=hi, age_adj_est=b[1], age_adj_lo=b[1] - t * se, age_adj_hi=b[1] + t * se, n_tbi=len(inj), n_ctl=len(ctl),
                 median_nuclei_per_donor=float(np.median(list(nn.values()))))
        if k == "homeo_microglia": r["reading"] = "homeostatic transcripts reduced" if hi < 0 else ("not reduced" if lo > -.5 else "inconclusive")
        rows.append(r)
    gl = [g for g in SETS["homeo_microglia"] if g in L.index]
    hg = pd.DataFrame({"gene": gl, "est": [L.loc[g, inj].mean() - L.loc[g, ctl].mean() for g in gl], "analysis": label})
    return pd.DataFrame(rows), hg


out, hgs = [], []
for mask, lab in [(meta.celltype_l2 == "Micro-PVM", "Micro-PVM (l2, primary)"), (meta.celltype_l3 == "Microglial cells", "Microglial cells (l3)"),
                  (meta.celltype_l3 == "Macrophages and Dendritic cells", "Macrophages and Dendritic cells (l3)")]:
    try: a, b = run(mask.fillna(False), lab); out.append(a); hgs.append(b)
    except Exception as e: print(lab, "not analysable:", e)
T = pd.concat(out); T.to_csv(f"{OUT}/human_GSE294775_programmes.tsv", sep="\t", index=False, float_format="%.4f")
pd.concat(hgs).to_csv(f"{OUT}/human_GSE294775_homeostatic_genes.tsv", sep="\t", index=False, float_format="%.3f")
pd.set_option("display.width", 220)
print(T[T.programme.isin(["homeo_microglia", "dam_lipid", "ifn_type1", "nfkb_cytokine", "mhc2_antigen", "complement"])].round(2).to_string(index=False))
print(pd.concat(hgs).pivot(index="gene", columns="analysis", values="est").round(2))
