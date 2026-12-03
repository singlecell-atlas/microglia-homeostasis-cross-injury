#!/usr/bin/env python3
"""discovery_s4 / spatial / 03 — pre-specified readings S1-S7 (docs/analysis_plans/stage4b_analysis_plan.md, S) on the spot tables
from 02_spatial.py. Animal (= section) is the unit. Scores are in sham-spot SD units (residualised on log UMI).
Primary landmark set = clear + probable; sensitivity = clear only (reported where n >= 2 per group)."""
import os  # GLIA_* path variables (publication export)
import sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, two_group, one_sample, ci
R = f"{P}/results/discovery_s4/spatial"
PROGS = ["homeo_microglia", "dam_lipid", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "complement", "reactive_astro_pan", "homeo_astrocyte", "proliferation", "neutrophil_check"]
AB = ["ab_Microglia", "ab_Astrocyte", "ab_Macrophage", "ab_Monocyte", "ab_Neutrophil", "ab_Neuron_pan", "ab_Oligodendrocyte"]
BL = ["0-500", "500-1000", "1000-1500", "1500-2500", ">2500"]
rows, S4, S5 = [], [], []


def add(**k):
    lo, hi = ci(k["est"], k["se"], k["df"]); k.update(lo=lo, hi=hi); rows.append(k)


def resid_homeo(SP):
    sh = SP.injury == "Sham"; Z = np.column_stack([np.ones(len(SP)), SP.ab_Microglia, SP.ab_Macrophage, SP.ab_Neutrophil])
    b, *_ = np.linalg.lstsq(Z[sh], SP.homeo_microglia[sh], rcond=None); r = SP.homeo_microglia - Z @ b
    return (r - r[sh].mean()) / r[sh].std(ddof=1)


def analyse(SP, inj_mask, sham_mask, label, conf_set):
    SP = SP.copy(); SP["homeo_microglia_abadj"] = resid_homeo(SP); Q = PROGS + AB + ["homeo_microglia_abadj"]
    ok_inj = inj_mask & SP.lesion_conf.isin(conf_set)
    A = SP[ok_inj | sham_mask].copy(); A["grp"] = np.where(ok_inj[ok_inj | sham_mask], "inj", "sham")
    bm = A.groupby(["gsm", "grp", "band"], observed=True)[Q].mean().reset_index()
    for q in Q:
        if q not in A: continue
        for b in BL:
            x = bm[bm.band == b]; e = two_group(x[x.grp == "inj"][q], x[x.grp == "sham"][q])
            add(analysis=label, conf="+".join(conf_set), reading="S1_band", quantity=q, band=b, est=e[0], se=e[1], df=e[2],
                n_inj=int((x.grp == "inj").sum()), n_sham=int((x.grp == "sham").sum()))
        w = bm.pivot_table(index=["gsm", "grp"], columns="band", values=q, observed=True).reset_index()
        if "0-500" in w and ">2500" in w:
            w["nf"] = w["0-500"] - w[">2500"]; e = two_group(w[w.grp == "inj"].nf, w[w.grp == "sham"].nf)
            add(analysis=label, conf="+".join(conf_set), reading="S1_near_minus_far", quantity=q, band="0-500 minus >2500", est=e[0], se=e[1], df=e[2],
                n_inj=int((w.grp == "inj").sum()), n_sham=int((w.grp == "sham").sum()))
        whole = A.groupby(["gsm", "grp"])[q].mean().reset_index(); e = two_group(whole[whole.grp == "inj"][q], whole[whole.grp == "sham"][q])
        add(analysis=label, conf="+".join(conf_set), reading="whole_section", quantity=q, band="all", est=e[0], se=e[1], df=e[2],
            n_inj=int((whole.grp == "inj").sum()), n_sham=int((whole.grp == "sham").sum()))
    # S2 extent: astrocyte pan-reactive vs microglial DAM, mid band (1000-2500) and near band, paired within injured animals
    for bands, nm in [(["1000-1500", "1500-2500"], "mid"), (["0-500"], "near")]:
        m = A[A.band.isin(bands)].groupby(["gsm", "grp"])[["reactive_astro_pan", "dam_lipid"]].mean().reset_index()
        sh = m[m.grp == "sham"][["reactive_astro_pan", "dam_lipid"]].mean(); x = m[m.grp == "inj"]
        d = (x.reactive_astro_pan - sh.reactive_astro_pan) - (x.dam_lipid - sh.dam_lipid); e = one_sample(d)
        add(analysis=label, conf="+".join(conf_set), reading=f"S2_astro_minus_DAM_{nm}", quantity="reactive_astro_pan - dam_lipid", band=nm, est=e[0], se=e[1], df=e[2],
            n_inj=len(x), n_sham=int((m.grp == "sham").sum()))
    # S4 compartments: excess-weighted mean distance within 3000 um
    I = A[(A.grp == "inj") & (A.dist_um <= 3000)]
    for gsm, g in I.groupby("gsm"):
        r = {"analysis": label, "gsm": gsm}
        for q in ["nfkb_cytokine", "ifn_type1", "mhc2_antigen", "dam_lipid", "reactive_astro_pan", "homeo_microglia_abadj"]:
            w = np.clip(g[q].values, 0, None) if q != "homeo_microglia_abadj" else np.clip(-g[q].values, 0, None)
            r[q] = float((w * g.dist_um.values).sum() / w.sum()) if w.sum() > 0 else np.nan
        S4.append(r)
        # S5 partial Spearman DAM vs homeostatic | microglial abundance, within 2500 um
        h = g[g.dist_um <= 2500]
        if len(h) > 30:
            rk = h[["dam_lipid", "homeo_microglia", "ab_Microglia"]].rank()
            def res(y): Z = np.column_stack([np.ones(len(rk)), rk.ab_Microglia]); b, *_ = np.linalg.lstsq(Z, rk[y], rcond=None); return rk[y] - Z @ b
            S5.append(dict(analysis=label, gsm=gsm, n_spots=len(h), partial_spearman=float(np.corrcoef(res("dam_lipid"), res("homeo_microglia"))[0, 1])))
    s4 = pd.DataFrame([r for r in S4 if r["analysis"] == label])
    if len(s4) >= 2:
        for a, b in [("ifn_type1", "nfkb_cytokine"), ("mhc2_antigen", "nfkb_cytokine"), ("reactive_astro_pan", "dam_lipid"), ("homeo_microglia_abadj", "dam_lipid")]:
            e = one_sample(s4[a] - s4[b])
            add(analysis=label, conf="+".join(conf_set), reading="S4_weighted_distance_diff", quantity=f"{a} - {b} (um)", band="<=3000", est=e[0], se=e[1], df=e[2],
                n_inj=len(s4), n_sham=0)


E1 = pd.read_csv(f"{R}/GSE313407_exp1_spots.tsv.gz", sep="\t"); E2 = pd.read_csv(f"{R}/GSE313407_exp2_spots.tsv.gz", sep="\t")
for day in ["2", "7"]:
    for conf in (["clear", "probable"], ["clear"]):
        S = E1[E1.day.astype(str) == day]
        analyse(S, (S.injury == "CCI"), (S.injury == "Sham"), f"exp1_CCI_vs_sham_d{day}", conf)
        # S6 within-laboratory replication: exp2 control-antibody CCI vs exp1 shams
        S = E2[(E2.day.astype(str) == day) & (((E2.injury == "CCI") & (E2.treat == "Ctrl")) | ((E2.injury == "Sham") & (E2.exp == "exp1")))]
        analyse(S, (S.injury == "CCI"), (S.injury == "Sham"), f"S6_exp2ctrlAb_vs_exp1sham_d{day}", conf)
    # S7 perturbation: GR1 vs control antibody (both injured, exp2); whole section, near band
    S = E2[(E2.day.astype(str) == day) & (E2.exp == "exp2")].copy()
    S["homeo_microglia_abadj"] = resid_homeo(pd.concat([S, E2[(E2.injury == "Sham")]]).iloc[:len(S)]) if False else np.nan
    for q in PROGS + AB:
        for nm, sel in [("whole_section", S.index == S.index), ("0-500", (S.band == "0-500") & S.lesion_conf.isin(["clear", "probable"]))]:
            m = S[sel].groupby(["gsm", "treat"])[q].mean().reset_index(); e = two_group(m[m.treat == "GR"][q], m[m.treat == "Ctrl"][q])
            add(analysis=f"S7_GR1_vs_ctrlAb_d{day}", conf="all" if nm == "whole_section" else "clear+probable", reading="S7", quantity=q, band=nm, est=e[0], se=e[1], df=e[2],
                n_inj=int((m.treat == "GR").sum()), n_sham=int((m.treat == "Ctrl").sum()))
T = pd.DataFrame(rows); T.to_csv(f"{R}/spatial_readings.tsv", sep="\t", index=False)
pd.DataFrame(S4).to_csv(f"{R}/spatial_S4_weighted_distance.tsv", sep="\t", index=False); pd.DataFrame(S5).to_csv(f"{R}/spatial_S5_partial_spearman.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
K = ["homeo_microglia", "homeo_microglia_abadj", "dam_lipid", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "reactive_astro_pan", "homeo_astrocyte", "ab_Microglia", "ab_Neutrophil", "neutrophil_check", "ab_Astrocyte"]
x = T[(T.conf == "clear+probable") & T.reading.isin(["S1_near_minus_far", "whole_section"]) & T.quantity.isin(K)]
print(x[["analysis", "reading", "quantity", "est", "lo", "hi", "n_inj", "n_sham"]].round(2).to_string(index=False))
print(T[T.reading.str.startswith(("S2", "S4"))][["analysis", "conf", "reading", "quantity", "est", "lo", "hi", "n_inj"]].round(2).to_string(index=False))
y = T[(T.reading == "S7") & T.quantity.isin(K)]
print(y[["analysis", "band", "quantity", "est", "lo", "hi", "n_inj", "n_sham"]].round(2).to_string(index=False))
