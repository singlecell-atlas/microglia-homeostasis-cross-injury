#!/usr/bin/env python3
"""discovery_s4 / proteomics / 07 (Addendum PX1, docs/analysis_plans/stage4d_addendum_proteomics.md): sorted-glia proteomes
PXD067584 (CCI 30 dpi, ipsilateral microglia and astrocytes; vehicle TBI vs sham, 5 v 5 per age) and PXD045168 (neonatal
rat HI 72 h, CD11b/c microglia, HI vs sham 5 v 5). DIA-NN pg_matrix -> log2, median-centred, complete case per comparison,
programme scores (20 bins from control means, curated genes excluded, >= 4 proteins), two-group animal t. Purity shift and
purity-corrected homeostatic effect as 06_tp_purity.py (now pre-specified). Usage: DATA=<dir> 07_sorted_glia_px1.py PXD067584|PXD045168"""
import os, re, sys, glob
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, two_group, ci
D = os.environ.get("DATA", os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "staging/s4d/proteomics")); DS = sys.argv[1]; OUT = f"{P}/results/discovery_s4/stage4d"
pr = pd.read_csv(f"{P}/analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
SETS = {r.programme: [g.upper() for g in r.genes.split(",")] for r in pr.itertuples() if not r.genes.startswith("PATTERN:")}
CUR = set(g for v in SETS.values() for g in v)
R = pd.read_csv(f"{P}/results/discovery_s4/spatial/reference_full_profiles.tsv.gz", sep="\t", index_col=0)
NONMY = ["Astrocyte", "Oligodendrocyte", "OPC", "Neuron_In", "Neuron_pan", "Endothelial", "Pericyte", "Fibroblast", "Ependymal"]
def enriched(ct, others):
    o = R[others].max(1); thr = R.loc[R[ct] > 0, ct].median(); return set(R.index[(R[ct] >= 4 * o.clip(lower=1e-6)) & (R[ct] > thr)].str.upper())
EN = {"Microglia": enriched("Microglia", NONMY), "Astrocyte": enriched("Astrocyte", [c for c in NONMY + ["Microglia", "Macrophage"] if c != "Astrocyte"]),
      "Endothelial": enriched("Endothelial", [c for c in NONMY + ["Microglia", "Macrophage"] if c != "Endothelial"]),
      "Oligodendrocyte": enriched("Oligodendrocyte", [c for c in NONMY + ["Microglia", "Macrophage"] if c != "Oligodendrocyte"])}


def load(path):
    X = pd.read_csv(path, sep="\t", low_memory=False); qc = [c for c in X.columns if c.endswith(".d") or c.endswith(".raw") or "\\" in c]
    L = np.log2(X[qc].apply(pd.to_numeric, errors="coerce").replace(0, np.nan)); L.columns = [re.split(r"[\\/]", c)[-1] for c in qc]
    L = L - L.median(); L.index = X["Genes"].astype(str).str.split(";").str[0].str.upper(); return L.groupby(level=0).mean()


def analyse(L, inj, ctl, label, home):
    A = L[inj + ctl].dropna(); cm = A[ctl].mean(1); bins = pd.qcut(cm.rank(method="first"), 20, labels=False); pool = ~A.index.isin(CUR)
    bm = {b: A[pool & (bins.values == b)].mean() for b in range(20)}; rows = []
    for k, v in SETS.items():
        g = [x for x in v if x in A.index]
        if len(g) < 4: continue
        w = bins.loc[g].value_counts(normalize=True); sc = A.loc[g].mean() - sum(w[b] * bm[b] for b in w.index)
        e = two_group(sc[inj], sc[ctl]); lo, hi = ci(*e); rows.append(dict(analysis=label, programme=k.lower(), n_proteins=len(g), est=e[0], se=e[1], df=e[2], lo=lo, hi=hi))
    prog = pd.DataFrame(rows)
    ge = pd.DataFrame({"est": A[inj].mean(1) - A[ctl].mean(1)})
    s2 = (A[inj].var(1, ddof=1) * (len(inj) - 1) + A[ctl].var(1, ddof=1) * (len(ctl) - 1)) / (len(inj) + len(ctl) - 2)
    ge["se"] = np.sqrt(s2 * (1 / len(inj) + 1 / len(ctl))); ge["df"] = len(inj) + len(ctl) - 2; ge["ctrl_abund"] = cm
    t = stats.t.ppf(.975, ge.df); ge["lo"] = ge.est - t * ge.se; ge["hi"] = ge.est + t * ge.se; ge["analysis"] = label
    pur = []
    for ct, s in EN.items():
        x = ge[ge.index.isin(s) & ~ge.index.isin(CUR)].est
        if len(x) >= 5:
            rng = np.random.default_rng(1); b = [np.median(rng.choice(x.values, len(x))) for _ in range(2000)]
            pur.append(dict(analysis=label, quantity=f"purity_shift_{ct}", n=len(x), est=np.median(x), lo=np.quantile(b, .025), hi=np.quantile(b, .975)))
    hs = SETS[home]; h = ge[ge.index.isin(hs)]; home_ct = "Microglia" if home == "HOMEO_MICROGLIA" else "Astrocyte"
    sh = [p for p in pur if p["quantity"] == f"purity_shift_{home_ct}"]
    if len(h) >= 4 and sh:
        m = h.est.mean() - sh[0]["est"]; se = h.est.std(ddof=1) / np.sqrt(len(h)); tq = stats.t.ppf(.975, len(h) - 1)
        pur.append(dict(analysis=label, quantity=f"{home.lower()}_purity_corrected_mean", n=len(h), est=m, lo=m - tq * se, hi=m + tq * se))
    hp = prog[prog.programme == home.lower()]
    if len(hp):
        r = hp.iloc[0]; rd = "protein loss" if r.hi < 0 else ("no loss" if r.lo > -.5 else "inconclusive")
        pur.append(dict(analysis=label, quantity=f"reading_{home.lower()}", n=int(r.n_proteins), est=r.est, lo=r.lo, hi=r.hi, reading=rd))
    return prog, ge[ge.index.isin(SETS["HOMEO_MICROGLIA"] + SETS["HOMEO_ASTROCYTE"])].reset_index(names="gene"), pd.DataFrame(pur), ge.reset_index(names="gene")


SETS = {k.upper(): v for k, v in SETS.items()}
progs, homs, purs, alls = [], [], [], []
if DS == "PXD067584":
    for age, f in [("3", "3month_TBI_exo"), ("15", "15month_TBI_exo"), ("20", "20month_TBI_exo")]:
        L = load(f"{D}/PXD067584/{f}.pg_matrix.tsv")
        inj = [c for c in L.columns if re.match(rf"PB_SA_{age}TBI_Ipsi_\d", c)]; ctl = [c for c in L.columns if re.match(rf"PB_SA_{age}Sham_Ipsi_\d", c)]
        assert len(inj) == 5 and len(ctl) == 5, (age, inj, ctl)
        out = analyse(L, inj, ctl, f"PXD067584_microglia_{age}mo_TBIveh_vs_sham", "HOMEO_MICROGLIA")
        for a, b in zip([progs, homs, purs, alls], out): a.append(b)
    for age in ["3", "15", "20"]:
        L = load(f"{D}/PXD067584/{age}m_Ast_TBIshamExo_LR_report.pg_matrix.tsv")
        inj = [c for c in L.columns if re.match(rf"PB_SA_Ast_{age}mo_TBI_Ipsi_\d", c)]; ctl = [c for c in L.columns if re.match(rf"PB_SA_Ast_{age}mo_Sham_Ipsi_\d", c)]
        assert len(inj) == 5 and len(ctl) == 5, (age, inj, ctl)
        out = analyse(L, inj, ctl, f"PXD067584_astrocyte_{age}mo_TBIveh_vs_sham", "HOMEO_ASTROCYTE")
        for a, b in zip([progs, homs, purs, alls], out): a.append(b)
else:
    f = glob.glob(f"{D}/PXD045168/**/*pg_matrix*.tsv", recursive=True); assert len(f) >= 1, "no pg_matrix: excluded"
    L = load(f[0]); inj = [c for c in L.columns if re.search(r"Microgli_HI_\d+_", c)]; ctl = [c for c in L.columns if re.search(r"Microgli_S_\d+_", c)]
    assert len(inj) >= 3 and len(ctl) >= 3, (inj, ctl)
    out = analyse(L, inj, ctl, "PXD045168_neonatalHI72h_microglia_HI_vs_sham", "HOMEO_MICROGLIA")
    for a, b in zip([progs, homs, purs, alls], out): a.append(b)
w = lambda x, n: pd.concat(x).to_csv(f"{OUT}/{DS}_{n}", sep="\t", index=False, float_format="%.4g")
w(progs, "programme_effects.tsv"); w(homs, "homeostatic_proteins.tsv"); w(purs, "purity_readings.tsv"); w(alls, "protein_effects.tsv.gz")
pd.set_option("display.width", 220)
P_ = pd.concat(progs); print(P_[P_.programme.isin(["homeo_microglia", "homeo_astrocyte", "dam_lipid", "ifn_type1", "mhc2_antigen", "complement", "reactive_astro_pan", "proliferation", "homeo_endothelial_bbb", "homeo_neuron_synaptic"])].round(2).to_string(index=False))
print(pd.concat(purs).round(3).to_string(index=False)); print(pd.concat(homs).round(2).to_string(index=False))
