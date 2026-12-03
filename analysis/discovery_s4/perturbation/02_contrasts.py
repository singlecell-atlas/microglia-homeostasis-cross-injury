#!/usr/bin/env python3
"""discovery_s4 / perturbation / 02 (plan stage4b X): programme scores (common_score.R, identical scoring rule) for each
perturbation dataset and cell type, then genotype x injury contrasts with the animal as the unit:
  injury effect within each genotype, mutant − control genotype in injured animals, and the interaction
  (mutant injury effect − control injury effect); cell-mean model, pooled residual variance, df = n − (number of groups).
Positive controls (pre-specified): GSE328709 ifn_type1 lower in KO-TBI than WT-TBI; GSE175430 macrophage+monocyte fraction of
CD45+ cells lower in KO-TBI; GSE276182 astrocyte nfkb_cytokine higher with IKK2 GoF / lower with IKK2 LoF in injured mice.
Runs on gpu-03 (data there). Usage: 02_contrasts.py GSE328709|GSE175430|GSE276182"""
import os  # GLIA_* path variables (publication export)
import subprocess, sys, io, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); ROOT = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/perturbation"))
OUT = P / "results/discovery_s4/perturbation"; S = sys.argv[1]
WORK = ROOT / "score"; WORK.mkdir(exist_ok=True)
META = pd.read_csv(OUT / "perturbation_sample_metadata.tsv", sep="\t"); META = META[META.study == S]
SIF = os.environ.get("BIOC_SIF", "bioconductor.sif")


def score(cts, sheet, tag):
    c = WORK / f"{tag}_counts.tsv.gz"; s = WORK / f"{tag}_samples.tsv"; o = WORK / f"{tag}_scores.tsv"
    if not o.exists():   # two-phase: inputs are written here; run_02.sh scores them with common_score.R (Bioconductor container)
        cts.to_csv(c, sep="\t"); sheet.to_csv(s, sep="\t", index=False); PENDING.append(tag); return None
    return pd.read_csv(o, sep="\t")


def cellmeans(df, val):
    g = df.groupby("group")[val]; m = g.mean(); n = g.size()
    resid = df[val] - df.group.map(m); dfr = len(df) - len(m)
    s2 = (resid**2).sum() / dfr if dfr > 0 else np.nan
    return m, n, s2, dfr


def contrast(m, n, s2, dfr, w):
    est = sum(w[k] * m[k] for k in w); se = np.sqrt(s2 * sum(w[k]**2 / n[k] for k in w)); t = stats.t.ppf(.975, dfr)
    return est, se, dfr, est - t * se, est + t * se, 2 * stats.t.sf(abs(est / se), dfr)


PENDING = []
rows = []
def run_contrasts(sc, celltype, mut, ctl):
    if sc is None: return
    for pg, d in sc.groupby("programme"):
        m, n, s2, dfr = cellmeans(d, "score")
        need = [f"{mut}_TBI", f"{mut}_Control", f"{ctl}_TBI", f"{ctl}_Control"]
        if not all(k in m.index and n[k] >= 2 for k in need) or not np.isfinite(s2): continue
        C = {"injury_effect_" + ctl: {f"{ctl}_TBI": 1, f"{ctl}_Control": -1}, "injury_effect_" + mut: {f"{mut}_TBI": 1, f"{mut}_Control": -1},
             "mutant_minus_control_in_TBI": {f"{mut}_TBI": 1, f"{ctl}_TBI": -1}, "mutant_minus_control_in_sham": {f"{mut}_Control": 1, f"{ctl}_Control": -1},
             "interaction": {f"{mut}_TBI": 1, f"{mut}_Control": -1, f"{ctl}_TBI": -1, f"{ctl}_Control": 1}}
        for cn, w in C.items():
            e = contrast(m, n, s2, dfr, w)
            rows.append(dict(study=S, celltype=celltype, mutant=mut, programme=pg, contrast=cn, est=e[0], se=e[1], df=e[2], lo=e[3], hi=e[4], p=e[5],
                             n_groups=dict(n), n_genes=int(d.n_genes.iloc[0])))


if S in ("GSE328709", "GSE175430"):
    pbc = pd.read_csv(ROOT / f"m03/stage5_pb/{S}_pseudobulk_counts.tsv.gz", sep="\t", index_col=0)
    pbm = pd.read_csv(ROOT / f"m03/stage5_pb/{S}_pseudobulk_meta.tsv", sep="\t")
    idc = [c for c in pbm.columns if c in ("pseudobulk_id", "pb_id", "id")][0]
    pbm["group"] = pbm["sample"].map(dict(zip(META.gsm, META.group)))
    # composition (positive control for CCR2): per-animal fractions of each cell type among all annotated cells
    comp = pbm.pivot_table(index="sample", columns="celltype", values="n_cells", aggfunc="sum").fillna(0)
    frac = comp.div(comp.sum(1), axis=0); frac["mac_mono"] = frac.get("Macrophage", 0) + frac.get("Monocyte", 0)
    frac["group"] = frac.index.map(dict(zip(META.gsm, META.group))); frac.to_csv(OUT / f"{S}_composition.tsv", sep="\t")
    for q in ["mac_mono", "Microglia"]:
        if q not in frac: continue
        m, n, s2, dfr = cellmeans(frac.reset_index(), q)
        for cn, w in {"KO_minus_WT_in_TBI": {"KO_TBI": 1, "WT_TBI": -1}, "injury_effect_WT": {"WT_TBI": 1, "WT_Control": -1}}.items():
            if all(k in m.index for k in w):
                e = contrast(m, n, s2, dfr, w); rows.append(dict(study=S, celltype="composition", mutant="KO", programme=f"frac_{q}", contrast=cn,
                                                               est=e[0], se=e[1], df=e[2], lo=e[3], hi=e[4], p=e[5], n_groups=dict(n), n_genes=np.nan))
    for ct in ["Microglia"]:
        sub = pbm[(pbm.celltype == ct) & (pbm.n_cells >= 10)]
        cts = pbc[sub[idc]]; sheet = pd.DataFrame({"sample": sub[idc].values, "group": sub.group.values, "is_ctrl": sub.group.str.endswith("_Control").values})
        sc = score(cts, sheet, f"{S}_{ct}"); run_contrasts(sc, ct, "KO", "WT")
else:   # GSE276182 bulk
    cnt = pd.read_csv(ROOT / "GSE276182_gene_count_TBI.txt.gz", sep="\t")
    # column codes (verified against GEO group sizes): Az = ACSA-2+ astrocytes, Mg = CD11b+; C = control genotype,
    # EE = IKK2 constitutively active (GoF), KD = IKK2 kinase-dead (LoF); S = sham, ip_T = injured (CHI 3 d)
    scols = [c for c in cnt.columns if re.match(r"(Az|Mg)(C|EE|KD)_(ip_T|S)\d+$", c)]
    num = cnt.set_index("gene_name")[scols]; num = num[num.index.notna()].groupby(level=0).sum()
    GENO = {"C": "Control", "EE": "IKK2_GoF", "KD": "IKK2_LoF"}
    def parse(c):
        m = re.match(r"(Az|Mg)(C|EE|KD)_(ip_T|S)\d+", c); return ("bulk_astrocyte" if m.group(1) == "Az" else "bulk_CD11b", f"{GENO[m.group(2)]}_{'TBI' if m.group(3) == 'ip_T' else 'Control'}")
    info = pd.DataFrame([(c,) + parse(c) for c in num.columns], columns=["col", "assay", "group"])
    chk = info.groupby(["assay", "group"]).size(); ref = META.groupby(["assay", "group"]).size()
    assert chk.sort_index().equals(ref.sort_index()), (chk, ref)
    META = info.rename(columns={"col": "gsm"}); colmap = {c: c for c in num.columns}
    for assay, ct in [("bulk_astrocyte", "Astrocyte"), ("bulk_CD11b", "CD11b")]:
        mm = META[META.assay == assay]; cts = num[[colmap[g] for g in mm.gsm]]; cts.columns = mm.gsm.values
        sheet = pd.DataFrame({"sample": mm.gsm.values, "group": mm.group.values, "is_ctrl": mm.group.str.endswith("_Control").values})
        sc = score(cts, sheet, f"{S}_{ct}")
        for mut in ["IKK2_GoF", "IKK2_LoF"]: run_contrasts(None if sc is None else sc[sc.group.str.startswith((mut, "Control_"))], ct, mut, "Control")
if PENDING: print("PENDING", " ".join(PENDING)); sys.exit(3)
R = pd.DataFrame(rows); R.to_csv(OUT / f"{S}_contrasts.tsv", sep="\t", index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 200)
SEL = ["homeo_microglia", "dam_lipid", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "proliferation", "reactive_astro_pan", "homeo_astrocyte", "complement", "frac_mac_mono", "frac_Microglia"]
print(R[R.programme.isin(SEL)][["celltype", "mutant", "programme", "contrast", "est", "lo", "hi", "p"]].round(3).to_string(index=False))
