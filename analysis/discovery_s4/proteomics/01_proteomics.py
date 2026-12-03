#!/usr/bin/env python3
"""
discovery_s4 / proteomics / 01 (plan: stage4b Addendum P). Per-sample processed protein matrices -> per-dataset log2,
median-centred per sample; technical/region replicates averaged within animal; complete-case per comparison (>= 2 per group).
P1: per-protein effects (two-group, animal unit) and within-category DL + HK across laboratories; P2: programme scores with the
identical background-relative rule on protein log2 abundance (proteins quantified in every sample of the comparison; bins from
control means; >= 4 proteins); P4 time course for PXD025077 when available. Runs on gpu-03 (data there), scanpy container.
Sample keys: PXD011418 Reading-samples.docx (groups I 1-hit 48 h, II 1-hit 1 wk, III sham 48 h, IV 3-hit 1 wk, V 3-hit 48 h;
regions I cortex ipsi, J cortex contra, G hippocampus ipsi, H hippocampus contra); PXD051093 C = sham, TBI = 1 d,
Rec = 7 d (per inventory: sham, 1 d, 7 d); PXD055505 C = control (sham), Q = ischaemia; PXD033628 condition setup (C = naive,
3/7/28 = days; -F/-M sex). Excluded (pre-specified rule, sample key ambiguous): PXD031930, PXD053772; PXD055588 has no
per-sample key (authors' group-level output used descriptively only).
"""
import os  # GLIA_* path variables (publication export)
import re, sys, zipfile, io
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, two_group, dl, ci
D = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/proteomics")); OUT = Path(P) / "results/discovery_s4/proteomics"; OUT.mkdir(parents=True, exist_ok=True)
NBIN = 20


def gene_from(desc):
    m = re.search(r"GN=([^\s]+)", str(desc)); return m.group(1) if m else np.nan


def finish(M, genes, meta):
    """M: proteins x samples raw intensities; genes: symbol per row; meta: sample -> (animal, group). Returns animal x protein log2."""
    L = np.log2(M.replace(0, np.nan).astype(float)); L = L - L.median()                 # median-centre per sample
    L.index = genes; L = L[L.index.notna() & (L.index != "nan")]
    L.index = [str(g).split(";")[0] for g in L.index]
    L = L.groupby(level=0).mean()                                                         # one row per gene symbol
    cols = [c for c in L.columns if c in meta]
    A = L[cols].T.groupby([meta[c][0] for c in cols]).mean().T                           # average technical/region replicates within animal
    grp = {meta[c][0]: meta[c][1] for c in cols}
    return A, grp


def load():
    sets = {}
    # PXD011418 (DIA-NN pg_matrix, timsTOF): cortex ipsilateral (region I) primary
    pg = pd.read_csv(D / "PXD011418/report.pg_matrix.tsv", sep="\t")
    qc = [c for c in pg.columns if c.endswith(".d")]
    meta = {}
    for c in qc:
        m = re.search(r"\\(I|II|III|IV|V)-(\d)-([GHIJ])_", c)
        if m and m.group(3) == "I": meta[c] = (f"{m.group(1)}-{m.group(2)}", m.group(1))
    sets["PXD011418"] = finish(pg[qc], pg.Genes.values, meta)
    # PXD051093 (Spectronaut PG MS2 quantity), four hippocampal subregions averaged within animal
    x = pd.read_excel(D / "PXD051093/PGMS2Quantity.xlsx")
    qc = [c for c in x.columns if c.endswith("PG.MS2Quantity")]
    meta = {c: (re.search(r"\] (\w+?\d)_", c).group(1), re.search(r"\] ([A-Za-z]+)\d_", c).group(1)) for c in qc}
    xx = x[qc].apply(pd.to_numeric, errors="coerce"); sets["PXD051093"] = finish(xx, x["PG.Genes"].values, meta)
    # PXD055505 (Proteome Discoverer, brain)
    b = pd.read_excel(D / "PXD055505/Brain.xlsx")
    qc = [c for c in b.columns if c.startswith("Abundance: ") and c.endswith(": Sample")]
    meta = {c: (c.split(": ")[1], c.split(": ")[1][0]) for c in qc}
    sets["PXD055505"] = finish(b[qc], b.Description.map(gene_from).values, meta)
    # PXD033628 (Spectronaut, sorted microglia)
    z = zipfile.ZipFile(D / "PXD033628/Protein_report.zip")
    rep = pd.read_csv(io.BytesIO(z.read("20201127_151416_2011_YD_42_Protein_Report.xls")), sep="\t")
    cs = pd.read_csv(io.BytesIO(z.read("YD_2011_condition setup.txt")), sep="\t")
    cond = dict(zip(cs["File Name"].astype(str), cs["Condition"].astype(str)))
    qc = [c for c in rep.columns if c.endswith("PG.Quantity")]
    meta = {}
    for c in qc:
        f = re.search(r"\] (\S+)\.htrms", c).group(1)
        if f in cond: meta[c] = (f, cond[f])
    xx = rep[qc].apply(pd.to_numeric, errors="coerce"); sets["PXD033628"] = finish(xx, rep["PG.Genes"].values, meta)
    return sets


# comparisons: dataset -> (category, injured groups, control groups, label, primary?)
COMP = [("PXD011418", "TBI_bulk", ["I"], ["III"], "CHI 1-hit 48 h vs sham, ipsilateral cortex", True),
        ("PXD011418", "TBI_bulk", ["I", "V"], ["III"], "CHI 1- and 3-hit 48 h vs sham (sensitivity)", False),
        ("PXD011418", "TBI_bulk", ["II"], ["III"], "CHI 1-hit 1 wk vs sham 48 h (secondary)", False),
        ("PXD051093", "TBI_bulk", ["TBI"], ["C"], "CCI 1 d vs sham, hippocampus", True),
        ("PXD051093", "TBI_bulk", ["Rec"], ["C"], "CCI 7 d vs sham, hippocampus (secondary)", False),
        ("PXD055505", "Isc_bulk", ["Q"], ["C"], "MCAO 24 h vs sham, brain", True),
        ("PXD033628", "TBI_microglia", ["3-F", "3-M"], ["C-F", "C-M"], "mFPI 3 d vs naive, sorted microglia", True),
        ("PXD033628", "TBI_microglia", ["7-F", "7-M"], ["C-F", "C-M"], "mFPI 7 d vs naive, sorted microglia", False),
        ("PXD033628", "TBI_microglia", ["28-F", "28-M"], ["C-F", "C-M"], "mFPI 28 d vs naive, sorted microglia", False)]


def programme_scores(A, ctrl_cols, sets_):
    X = A.dropna()                                                                       # quantified in every sample of the comparison
    cm = X[ctrl_cols].mean(1); bins = pd.qcut(cm.rank(method="first"), NBIN, labels=False)
    cur = set(g.upper() for v in sets_.values() for g in v); up = X.index.str.upper()
    pool = ~up.isin(cur); res = {}
    bmean = {b: X[pool & (bins.values == b)].mean() for b in range(NBIN)}
    for k, v in sets_.items():
        ix = up.isin([g.upper() for g in v])
        if ix.sum() < 4: continue
        w = pd.Series(bins.values[ix]).value_counts(normalize=True)
        res[k] = X[ix].mean() - sum(w[b] * bmean[b] for b in w.index); res[k + "__n"] = int(ix.sum())
    return res


def main():
    pr = pd.read_csv(Path(P) / "analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
    S = load(); prot_rows, prog_rows = [], []
    for ds, (A, grp) in S.items():
        print(ds, A.shape, pd.Series(grp).value_counts().to_dict(), flush=True)
    sets_ = {r.programme: r.genes.split(",") for r in pr.itertuples() if not r.genes.startswith("PATTERN:")}
    for ds, cat, inj, ctl, lab, prim in COMP:
        A, grp = S[ds]; ci_ = [a for a in A.columns if grp[a] in inj]; cc = [a for a in A.columns if grp[a] in ctl]
        B = A[ci_ + cc]; ok = (B[ci_].notna().sum(1) >= 2) & (B[cc].notna().sum(1) >= 2); B = B[ok]
        for g, r in B.iterrows():
            e = two_group(r[ci_], r[cc]); prot_rows.append(dict(dataset=ds, category=cat, contrast=lab, primary=prim, gene=g, est=e[0], se=e[1], df=e[2],
                                                                n_inj=int(r[ci_].notna().sum()), n_ctl=int(r[cc].notna().sum())))
        sc = programme_scores(A[ci_ + cc], cc, sets_)
        for k, v in sc.items():
            if k.endswith("__n"): continue
            e = two_group(v[ci_], v[cc]); lo, hi = ci(*e)
            prog_rows.append(dict(dataset=ds, category=cat, contrast=lab, primary=prim, programme=k, n_proteins=sc[k + "__n"], est=e[0], se=e[1], df=e[2], lo=lo, hi=hi,
                                  n_inj=len(ci_), n_ctl=len(cc)))
        print(ds, lab, "proteins", len(B), "complete for scores", int(A[ci_ + cc].dropna().shape[0]), flush=True)
    PR = pd.DataFrame(prot_rows); PR.to_csv(OUT / "protein_effects.tsv.gz", sep="\t", index=False)
    PG = pd.DataFrame(prog_rows); PG.to_csv(OUT / "programme_effects.tsv", sep="\t", index=False)
    # P1 within-category meta across laboratories (primary contrasts, bulk only)
    m = []
    for cat in ["TBI_bulk", "Isc_bulk"]:
        x = PR[(PR.category == cat) & PR.primary].dropna(subset=["se"]); x = x[x.se > 0]
        for g, gg in x.groupby("gene"):
            if gg.dataset.nunique() < 2: continue
            mu, lo, hi, p = dl(gg.est.values, gg.se.values)
            m.append(dict(category=cat, gene=g, k=len(gg), mean=mu, lo=lo, hi=hi, p=p, all_same_sign=bool((np.sign(gg.est) == np.sign(mu)).all())))
    M = pd.DataFrame(m); M.to_csv(OUT / "protein_meta_within_category.tsv", sep="\t", index=False)
    if not M.empty:
        rep = M[(M.all_same_sign) & ((M.lo > 0) | (M.hi < 0))]
        print("reproducible proteins:", rep.groupby("category").size().to_dict())
    pd.set_option("display.width", 220)
    K = ["homeo_microglia", "dam_lipid", "complement", "reactive_astro_pan", "homeo_astrocyte", "mhc2_antigen", "ifn_type1", "nfkb_cytokine", "lipid_handling", "glycolysis", "homeo_neuron_synaptic", "homeo_oligodendrocyte"]
    print(PG[PG.programme.isin(K)][["dataset", "contrast", "programme", "n_proteins", "est", "lo", "hi"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
