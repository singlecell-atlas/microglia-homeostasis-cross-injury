#!/usr/bin/env python3
"""discovery_s4 / translatome / 01 (Addendum TR1; Addendum PT1 §2): programme scores for bulk RNA datasets.
GSE225110 (Buckwalter; Cx3cr1-CreER RiboTag microglia IP and astrocyte IP after stroke vs sham, 4 h and 3 d; RSEM genes)
and GSE283556 (sorted microglia, whole brain, 8 months after CCI vs sham; salmon transcripts, lanes summed per GSM, gene
symbol via Ensembl transcript -> gene map from the GSE225110 RSEM tables). CPM >= 1 in >= 3 samples; log2(CPM+1); score =
programme mean minus the 20-bin background (bins from control means; curated genes excluded; >= 4 genes); two-group t
and sex-adjusted OLS (GSE225110). Positive controls per TR1. Usage: 01_bulk_programmes.py <data dir>"""
import re, sys, glob, gzip, os, urllib.request
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, two_group, ci
SRC = sys.argv[1]; OUT = f"{P}/results/discovery_s4/stage4d"
pr = pd.read_csv(f"{P}/analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
SETS = {r.programme: r.genes.split(",") for r in pr.itertuples() if not r.genes.startswith("PATTERN:")}; CUR = set(g for v in SETS.values() for g in v)
R = pd.read_csv(f"{P}/results/discovery_s4/spatial/reference_full_profiles.tsv.gz", sep="\t", index_col=0)
NONMY = ["Astrocyte", "Oligodendrocyte", "OPC", "Neuron_In", "Neuron_pan", "Endothelial", "Pericyte", "Fibroblast", "Ependymal"]
def enriched(ct, others):
    o = R[others].max(1); thr = R.loc[R[ct] > 0, ct].median(); return set(R.index[(R[ct] >= 4 * o.clip(lower=1e-6)) & (R[ct] > thr)])
EN_MG = enriched("Microglia", NONMY); EN_AS = enriched("Astrocyte", [c for c in NONMY + ["Microglia", "Macrophage"] if c != "Astrocyte"])


def gsm_meta(gse):
    t = urllib.request.urlopen(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief").read().decode()
    rows = []
    for b in t.split("^SAMPLE = ")[1:]:
        r = {"gsm": b.split("\n")[0].strip(), "title": re.search(r"!Sample_title = (.*)", b).group(1)}
        for k, v in re.findall(r"!Sample_characteristics_ch1 = ([^:]+): (.*)", b): r[k.strip().lower()] = v.strip()
        rows.append(r)
    return pd.DataFrame(rows)


def scores(C, ctrl):
    cpm = C / C.sum() * 1e6; keep = (cpm >= 1).sum(1) >= 3; L = np.log2(cpm[keep] + 1)
    cm = L[ctrl].mean(1); bins = pd.qcut(cm.rank(method="first"), 20, labels=False); pool = ~L.index.isin(CUR)
    bm = {b: L[pool & (bins.values == b)].mean() for b in range(20)}; out = {}
    for k, v in SETS.items():
        g = [x for x in v if x in L.index]
        if len(g) < 4: continue
        w = bins.loc[g].value_counts(normalize=True); out[k] = L.loc[g].mean() - sum(w[b] * bm[b] for b in w.index)
    return pd.DataFrame(out), L


def contrast(S, inj, ctl, sex=None):
    rows = []
    for k in S.columns:
        e = two_group(S.loc[inj, k], S.loc[ctl, k]); lo, hi = ci(*e); r = dict(programme=k, est=e[0], lo=lo, hi=hi, n_inj=len(inj), n_ctl=len(ctl))
        if sex is not None:
            idx = list(inj) + list(ctl); y = S.loc[idx, k].values; X = np.column_stack([np.ones(len(idx)), [1] * len(inj) + [0] * len(ctl), (sex.loc[idx] == "Male").astype(float)])
            b, res, *_ = np.linalg.lstsq(X, y, rcond=None); s2 = ((y - X @ b) ** 2).sum() / (len(y) - 3); se = np.sqrt(s2 * np.linalg.inv(X.T @ X)[1, 1]); t = stats.t.ppf(.975, len(y) - 3)
            r.update(sex_adj_est=b[1], sex_adj_lo=b[1] - t * se, sex_adj_hi=b[1] + t * se)
        rows.append(r)
    return pd.DataFrame(rows)


res, genes = [], []
# ---- GSE225110
M = gsm_meta("GSE225110"); f = {re.match(r"(GSM\d+)_", os.path.basename(x)).group(1): x for x in glob.glob(f"{SRC}/translatome/GSE225110/*.genes.results.gz")}
cnt = {}; sym = {}
for g, path in f.items():
    t = pd.read_csv(path, sep="\t")
    if "expected_count" not in t: print("excluded (deposited file has no counts):", os.path.basename(path)); continue   # GSM7039584 IP_110, GSM7039618 IP_98
    s = t.gene_id.str.split("_", n=1).str[1]
    cnt[g] = t.expected_count.groupby(s.values).sum()
C = pd.DataFrame(cnt).fillna(0); M = M.set_index("gsm").loc[C.columns]
M["ct"] = M["cell type"]; M["frac"] = M.fraction; M["trt"] = M.treatment; M["t"] = M.time
for ct, home in [("Microglia", "homeo_microglia"), ("Astrocyte", "homeo_astrocyte")]:
    for tp in ["3 days", "4 hours"]:
        sel = M[(M.ct == ct) & (M.frac == "IP") & (M.t == tp)]; inj = sel.index[sel.trt == "Stroke"]; ctl = sel.index[sel.trt == "Sham"]
        S, L = scores(C[sel.index], ctl); r = contrast(S, inj, ctl, M.sex.str.capitalize()); r["dataset"] = f"GSE225110_{ct}_IP_{tp.replace(' ', '')}"
        hr = r[r.programme == home].iloc[0]; r.loc[r.programme == home, "reading"] = ("ribosome-bound homeostatic mRNA reduced" if hr.hi < 0 else ("not reduced" if hr.lo > -.5 else "inconclusive"))
        # positive control (a): IP enrichment vs whole-brain input of the same time point
        inp = M[(M.frac == "Input") & (M.ct == ct) & (M.t == tp)].index
        if len(inp):
            cpm = C / C.sum() * 1e6; en = EN_MG if ct == "Microglia" else EN_AS; gg = [g for g in en if g in cpm.index and g not in CUR]
            lr = np.log2(cpm.loc[gg, sel.index[sel.index.isin(C.columns)]].mean(1) + 1) - np.log2(cpm.loc[gg, inp].mean(1) + 1)
            r["pc_a_IP_enrichment_median_log2"] = float(np.median(lr))
        res.append(r)
        gl = SETS[home]; d = pd.DataFrame({"gene": [g for g in gl if g in L.index]}); d["est"] = [L.loc[g, inj].mean() - L.loc[g, ctl].mean() for g in d.gene]
        d["dataset"] = f"GSE225110_{ct}_IP_{tp.replace(' ', '')}"; genes.append(d)
# ---- GSE283556 (microglia only)
M2 = gsm_meta("GSE283556").set_index("gsm"); mg = M2[M2["cell type"] == "Microglia"]
tx2g = {}
for path in list(f.values())[:1]:
    t = pd.read_csv(path, sep="\t", usecols=["gene_id", "transcript_id(s)"])
    for gid, txs in zip(t.gene_id, t["transcript_id(s)"]):
        for tx in txs.split(","): tx2g[tx.split("_")[0]] = gid.split("_", 1)[1]
cnt = {}
for g in mg.index:
    tot = None
    for path in glob.glob(f"{SRC}/temporal/GSE283556/{g}_*.quant.sf.gz"):
        q = pd.read_csv(path, sep="\t", usecols=["Name", "NumReads"]).set_index("Name").NumReads; tot = q if tot is None else tot.add(q, fill_value=0)
    if tot is None: continue
    s = pd.Series(tot.index.str.split(".").str[0]).map(tx2g).values; cnt[g] = tot.groupby(s).sum()
C2 = pd.DataFrame(cnt).fillna(0); mg = mg.loc[C2.columns]; inj = mg.index[mg.treatment == "TBI"]; ctl = mg.index[mg.treatment == "SHAM"]
S, L = scores(C2, ctl); r = contrast(S, inj, ctl); r["dataset"] = "GSE283556_microglia_8mo_CCI"; r["tx_mapped_frac"] = float(C2.sum().sum())
res.append(r); d = pd.DataFrame({"gene": [g for g in SETS["homeo_microglia"] if g in L.index]}); d["est"] = [L.loc[g, inj].mean() - L.loc[g, ctl].mean() for g in d.gene]; d["dataset"] = "GSE283556_microglia_8mo_CCI"; genes.append(d)
T = pd.concat(res); T.to_csv(f"{OUT}/bulk_rna_programmes.tsv", sep="\t", index=False, float_format="%.4f")
pd.concat(genes).to_csv(f"{OUT}/bulk_rna_homeostatic_genes.tsv", sep="\t", index=False, float_format="%.3f")
pd.set_option("display.width", 250)
print(T[T.programme.isin(["homeo_microglia", "homeo_astrocyte", "dam_lipid", "ifn_type1", "nfkb_cytokine", "mhc2_antigen", "reactive_astro_pan"])].round(2).to_string(index=False))
print(pd.concat(genes).pivot(index="gene", columns="dataset", values="est").round(2).to_string())
