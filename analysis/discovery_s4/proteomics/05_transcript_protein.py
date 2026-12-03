#!/usr/bin/env python3
"""discovery_s4 / proteomics / 05: Stage 4d transcript–protein comparisons (plan docs/analysis_plans/stage4d_analysis_plan.md §1,
TP1–TP6). Protein: PXD055588 sorted microglia tMCAO 24 h (paired IL − CL, 6 pairs, complete case) and PXD033628 sorted
microglia mFPI 3/7/28 d vs naive (protein_effects.tsv.gz). Transcript: per-gene DL/HK mean of microglial laboratory logFC
(ischaemia: 5 D80 LAB tests, stab wound excluded; TBI: 4 v4 laboratories). Cross-cohort comparison, not paired.
Inputs are small processed tables staged to gpu-01 scratch (DATA env var). Optional HALFLIFE env var: TSV gene<TAB>half_life.
Usage: DATA=<GLIA_DATA_ROOT>/staging/s4d/proteomics python 05_transcript_protein.py"""
import os, re, sys, io, zipfile
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, dl, one_sample, two_group, ci
D = os.environ.get("DATA", os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "staging/s4d/proteomics")); HL = os.environ.get("HALFLIFE")
OUT = f"{P}/results/discovery_s4/stage4d"; os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261130); NNULL, NBOOT = 1000, 2000

# ---------------- transcripts ----------------
G = pd.read_csv(f"{P}/results/discovery_s3_comparators/clean/gene_level.tsv.gz", sep="\t")
G = G[(G.celltype == "Microglia") & G.test.str.startswith("LAB_") & ~G.lab.str.startswith("Ninkovic")]
T = pd.read_csv(f"{P}/results/deg_v4/clean/lab_level.tsv.gz", sep="\t"); T = T[(T.analysis == "primary") & (T.celltype == "Microglia")]
SN = {"Dong_GSE332910", "Ji_Petretto"}
tx_abund = G.groupby("gene").ctrl_logCPM.mean()


def tx_meta(df, drop_sn=False):
    if drop_sn: df = df[~df.lab.isin(SN)]
    rows = {}
    for g, x in df.dropna(subset=["logFC", "SE"]).groupby("gene"):
        if len(x) < 3: continue
        mu, lo, hi, p = dl(x.logFC.values, x.SE.values)
        rows[g] = (mu, (hi - lo) / (2 * stats.t.ppf(.975, len(x) - 1)), lo, hi, len(x))
    return pd.DataFrame(rows, index=["t", "t_se", "t_lo", "t_hi", "t_k"]).T


TX = {"isc": tx_meta(G), "tbi": tx_meta(T), "isc_sc": tx_meta(G, True), "tbi_sc": tx_meta(T, True)}

# ---------------- proteins ----------------
key = pd.read_csv(f"{D}/PXD055588/an/exp_design_input.tsv", sep="\t"); key["s"] = key.label.str.split("BrookeW_").str[1]
X = pd.read_csv(f"{D}/PXD055588/Protein_Level_Output_LFQ_Qty_MS1_MS2.tsv", sep="\t", low_memory=False)
col = {re.search(r"BrookeW_(S\d+(?:_\d+)?)\.raw\.PG\.Quantity", c).group(1): c for c in X.columns if c.endswith("PG.Quantity") and "BrookeW_S" in c}
Lraw = np.log2(X[[col[s] for s in key.s]].apply(pd.to_numeric, errors="coerce").replace(0, np.nan)); Lraw.columns = list(key.s)
gn = X["PG.Genes"].astype(str).str.split(";").str[0]
det55 = Lraw.notna().mean(1).groupby(gn.values).max()
L = (Lraw - Lraw.median()); L.index = gn.values; L = L.groupby(level=0).mean()
il = key[key.condition == "Isotype_IL"].set_index("replicate").s; cl = key[key.condition == "Isotype_CL"].set_index("replicate").s
pairs = [(il[r], cl[r]) for r in il.index if r in cl.index]
Lc = L[[a for a, _ in pairs] + [b for _, b in pairs]].dropna()
d = np.column_stack([Lc[a].values - Lc[b].values for a, b in pairs])
pe = pd.DataFrame({"p": d.mean(1), "p_se": d.std(1, ddof=1) / np.sqrt(d.shape[1]), "p_df": d.shape[1] - 1}, index=Lc.index)
ab = Lraw.copy(); ab.index = gn.values; ab = ab.groupby(level=0).mean()
pe["p_abund"] = ab[[b for _, b in pairs]].mean(1).reindex(pe.index); pe["detect"] = det55.reindex(pe.index)
PROT = {"PXD055588_tMCAO_24h": (pe, "isc")}

z = zipfile.ZipFile(f"{D}/PXD033628/Protein_report.zip")
rep = pd.read_csv(io.BytesIO(z.read("20201127_151416_2011_YD_42_Protein_Report.xls")), sep="\t")
cs = pd.read_csv(io.BytesIO(z.read("YD_2011_condition setup.txt")), sep="\t"); cond = dict(zip(cs["File Name"].astype(str), cs["Condition"].astype(str)))
qc = [c for c in rep.columns if c.endswith("PG.Quantity")]
cmap = {c: cond.get(re.search(r"\] (\S+)\.htrms", c).group(1)) for c in qc}
R33 = np.log2(rep[qc].apply(pd.to_numeric, errors="coerce").replace(0, np.nan)); R33.index = rep["PG.Genes"].astype(str).str.split(";").str[0].values
ctrl_cols = [c for c in qc if cmap[c] in ("C-F", "C-M")]
ab33 = R33[ctrl_cols].mean(1).groupby(level=0).mean(); det33 = R33.notna().mean(1).groupby(level=0).max()
PE = pd.read_csv(f"{P}/results/discovery_s4/proteomics/protein_effects.tsv.gz", sep="\t"); PE = PE[PE.dataset == "PXD033628"]
for tp in ["3 d", "7 d", "28 d"]:
    f = PE[PE.contrast == f"mFPI {tp} vs naive, sorted microglia"].drop_duplicates("gene").set_index("gene")
    q = pd.DataFrame({"p": f.est, "p_se": f.se, "p_df": f["df"]}); q["p_abund"] = ab33.reindex(q.index); q["detect"] = det33.reindex(q.index)
    PROT[f"PXD033628_mFPI_{tp.replace(' ', '')}"] = (q, "tbi")

# ---------------- programmes ----------------
pr = pd.read_csv(f"{P}/analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
SETS = {r.programme: r.genes.split(",") for r in pr.itertuples() if not r.genes.startswith("PATTERN:")}
PAT = {r.programme: r.genes[8:] for r in pr.itertuples() if r.genes.startswith("PATTERN:")}
CUR = set(g for v in SETS.values() for g in v)


def sets_for(genes):
    s = {k: [g for g in v if g in genes] for k, v in SETS.items()}
    for k, pat in PAT.items(): s[k] = [g for g in genes if re.match(pat, g)]
    return s


def tint(x):
    e = one_sample(x); lo, hi = ci(*e); return e[0], lo, hi, len(np.asarray(x)[np.isfinite(x)])


def build(pname, tname):
    pe_, _ = PROT[pname]; tx = TX[tname]
    M = pe_.join(tx, how="inner").dropna(subset=["p", "p_se", "t", "t_se"])
    M["t_abund"] = tx_abund.reindex(M.index)
    M["delta"] = M.p - M.t; M["delta_se"] = np.sqrt(M.p_se**2 + M.t_se**2); M["A"] = np.sign(M.t) * (M.t - M.p)
    M["ab5"] = pd.qcut(M.p_abund.rank(method="first"), 5, labels=False); M["tb5"] = pd.qcut(M.t_abund.fillna(M.t_abund.median()).rank(method="first"), 5, labels=False)
    M["sgn"] = np.sign(M.t)
    M["tert"] = M.groupby("sgn").t.transform(lambda v: pd.qcut(v.abs().rank(method="first"), 3, labels=False))
    b = np.polyfit(M.t, M.p, 1); M["resid"] = M.p - np.polyval(b, M.t)
    return M, b


def null_sets(M, hg, strict):
    pool = M[~M.index.isin(CUR)]; keys = ["tb5", "ab5", "sgn"] + (["tert"] if strict else [])
    groups = {k: v.index.values for k, v in pool.groupby(keys)}
    relax = {k: v.index.values for k, v in pool.groupby(["tb5", "sgn"] + (["tert"] if strict else []))}
    picks = []
    for g in hg:
        r = M.loc[g]; k = tuple(r[c] for c in keys)
        cand = groups.get(k)
        if cand is None or len(cand) < 3: cand = relax.get(tuple(r[c] for c in keys if c != "ab5"), pool.index.values)
        picks.append(cand)
    return [[rng.choice(c) for c in picks] for _ in range(NNULL)]


rows_prog, rows_null, rows_spec, rows_cov, rows_gw, genes_out = [], [], [], [], [], []
HLtab = pd.read_csv(HL, sep="\t", index_col=0).iloc[:, 0] if HL else None
for pname, (pe_, cat) in PROT.items():
    for tname in ([cat, cat + "_sc", {"isc": "tbi", "tbi": "isc"}[cat]]):
        M, b = build(pname, tname); S = sets_for(set(M.index)); label = dict(protein=pname, transcript=tname, n_genes_both=len(M))
        primary = tname == cat
        if primary: genes_out.append(M.assign(protein=pname, transcript=tname, homeostatic=M.index.isin(SETS["homeo_microglia"])))
        sp_ = stats.spearmanr(M.t, M.p)[0]
        down = M[(M.t < -.5) & (M.t_hi < 0)]
        plo = down.p + stats.t.ppf(.975, down.p_df) * down.p_se
        rows_gw.append(dict(**label, slope=b[0], intercept=b[1], spearman=sp_, n_tx_down=len(down), frac_tx_down_protein_down=float((plo < 0).mean()) if len(down) else np.nan))
        for k, gl in S.items():
            if len(gl) < 4: continue
            x = M.loc[gl]; a = tint(x.A.values); dd = tint(x.delta.values)
            rows_prog.append(dict(**label, programme=k, n=len(gl), t_mean=x.t.mean(), p_mean=x.p.mean(), A=a[0], A_lo=a[1], A_hi=a[2], delta=dd[0], delta_lo=dd[1], delta_hi=dd[2], resid=x.resid.mean()))
        hg = S["homeo_microglia"]
        if len(hg) < 4: rows_null.append(dict(**label, reading="not readable (<4 homeostatic genes)")); continue
        hA = M.loc[hg, "A"].mean(); hR = M.loc[hg, "resid"].mean(); hD = M.loc[hg, "delta"].mean()
        res = dict(**label, n_homeo=len(hg), homeo_A=hA, homeo_resid=hR, homeo_delta=hD)
        for strict in (False, True):
            NS = null_sets(M, hg, strict); nA = np.array([M.loc[s, "A"].mean() for s in NS]); nR = np.array([M.loc[s, "resid"].mean() for s in NS])
            tag = "null2" if strict else "null1"
            res.update({f"{tag}_A_median": np.median(nA), f"{tag}_A_q025": np.quantile(nA, .025), f"{tag}_A_q975": np.quantile(nA, .975),
                        f"{tag}_A_p": 2 * min((nA <= hA).mean(), (nA >= hA).mean()), f"{tag}_resid_median": np.median(nR),
                        f"{tag}_resid_p": 2 * min((nR <= hR).mean(), (nR >= hR).mean())})
        oth = [g for k, gl in S.items() if k != "homeo_microglia" and len(gl) >= 4 for g in gl if g not in hg]
        st = stats.ttest_ind(M.loc[hg, "A"], M.loc[list(set(oth)), "A"], equal_var=False)
        diff = M.loc[hg, "A"].mean() - M.loc[list(set(oth)), "A"].mean(); se = diff / st.statistic if st.statistic else np.nan
        dfw = st.df if hasattr(st, "df") else len(hg) - 1
        res.update(pooled_other_diff=diff, pooled_other_lo=diff - stats.t.ppf(.975, dfw) * abs(se), pooled_other_hi=diff + stats.t.ppf(.975, dfw) * abs(se))
        a = tint(M.loc[hg, "A"].values); res.update(homeo_A_lo=a[1], homeo_A_hi=a[2])
        if a[1] > 0 and res["null1_A_p"] < .05 and res["pooled_other_lo"] > 0: rd = "R-TP-a homeostatic-specific dissociation"
        elif a[1] > 0: rd = "R-TP-b generic protein attenuation"
        elif a[1] <= 0 <= a[2]: rd = "R-TP-c no dissociation"
        else: rd = "attenuation negative (protein exceeds transcript)"
        res["reading"] = rd; rows_null.append(res)
        for k, gl in S.items():
            if k == "homeo_microglia" or len(gl) < 4: continue
            st = stats.ttest_ind(M.loc[hg, "A"], M.loc[gl, "A"], equal_var=False); diff = M.loc[hg, "A"].mean() - M.loc[gl, "A"].mean()
            se = abs(diff / st.statistic) if st.statistic else np.nan; dfw = st.df if hasattr(st, "df") else 2
            rows_spec.append(dict(**label, programme=k, diff=diff, lo=diff - stats.t.ppf(.975, dfw) * se, hi=diff + stats.t.ppf(.975, dfw) * se))
        if primary:   # TP5 determinants
            C = M.assign(homeo=M.index.isin(hg).astype(float), log_tabund=M.t_abund)
            covs = ["p_abund", "log_tabund", "detect"]
            if HLtab is not None: C["log_halflife"] = np.log(HLtab.reindex(C.index)); covs.append("log_halflife")
            covs = [c for c in covs if C[c].dropna().nunique() > 5]   # detectability is constant in complete-case sets
            for y in ["A", "resid"]:
                for cv in covs:
                    cc = C[[y, cv]].dropna()
                    if len(cc) < 20: continue
                    r0 = stats.spearmanr(cc[y], cc[cv])[0]; bs = []
                    for _ in range(NBOOT):
                        i = rng.integers(0, len(cc), len(cc)); bs.append(stats.spearmanr(cc[y].values[i], cc[cv].values[i])[0])
                    rows_cov.append(dict(**label, outcome=y, covariate=cv, n=len(cc), spearman=r0, lo=np.nanquantile(bs, .025), hi=np.nanquantile(bs, .975)))
                cc = C[[y, "homeo"] + covs].dropna(); Z = (cc[covs] - cc[covs].mean()) / cc[covs].std()
                Xd = np.column_stack([np.ones(len(cc)), cc.homeo, Z.values]); beta = np.linalg.lstsq(Xd, cc[y].values, rcond=None)[0]; bs = []
                for _ in range(NBOOT):
                    i = rng.integers(0, len(cc), len(cc))
                    if cc.homeo.values[i].sum() < 2: continue
                    bs.append(np.linalg.lstsq(Xd[i], cc[y].values[i], rcond=None)[0][1])
                rows_cov.append(dict(**label, outcome=y, covariate="homeostatic_indicator_adjusted(" + "+".join(covs) + ")", n=len(cc), spearman=np.nan, beta=beta[1],
                                     lo=np.quantile(bs, .025), hi=np.quantile(bs, .975)))
        if primary and HLtab is not None:   # 4d-TO: half-life of homeostatic vs matched genes
            NS = null_sets(M, hg, False); h = np.log(HLtab.reindex(hg)).dropna()
            nm = np.array([np.nanmedian(np.log(HLtab.reindex(s)).values) for s in NS])
            rows_cov.append(dict(**label, outcome="log_halflife_homeo_median_vs_matched", covariate="half-life", n=len(h), spearman=np.nan,
                                 beta=float(h.median() - np.nanmedian(nm)), lo=float(h.median() - np.nanquantile(nm, .975)), hi=float(h.median() - np.nanquantile(nm, .025))))

w = lambda df, n: df.to_csv(f"{OUT}/{n}", sep="\t", index=False, float_format="%.4g")
w(pd.DataFrame(rows_prog), "tp_programme_discordance.tsv"); w(pd.DataFrame(rows_null), "tp_homeostatic_readings.tsv")
w(pd.DataFrame(rows_spec), "tp_specificity.tsv"); w(pd.DataFrame(rows_cov), "tp_determinants.tsv"); w(pd.DataFrame(rows_gw), "tp_genomewide.tsv")
pd.concat(genes_out).reset_index(names="gene").to_csv(f"{OUT}/tp_gene_level.tsv.gz", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(pd.DataFrame(rows_null).drop(columns=[c for c in pd.DataFrame(rows_null).columns if "median" in c or "q0" in c], errors="ignore").round(3).to_string())
print(pd.DataFrame(rows_gw).round(3).to_string())
