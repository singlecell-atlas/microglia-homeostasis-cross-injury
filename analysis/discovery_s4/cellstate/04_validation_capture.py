#!/usr/bin/env python3
"""discovery_s4 / cellstate / 04 (plan docs/analysis_plans/stage4d_analysis_plan.md §5, 4d-CS).
(1) Held-out validation of the microglial within-stratum and low-reactive homeostatic (H) shift in two laboratories never
    used in stage4a: GSE175430 (Hsieh UCSF, CCI 4 d, WT 3 v 3) and GSE328709 (Newell Iowa, TBI 7 d, WT 4 v 3). Quantities
    and functions are the unchanged stage4a ones (02_cellstate.py). Readings V-CS1/V-CS2: both point estimates < 0 and the
    inverse-variance fixed-effect pooled 95% CI < 0.
(2) The stage4a population-wide criterion re-evaluated unchanged on TBI (k = 4) and, labelled secondary, with the validation
    laboratories added (k = 6, DL/HK).
(3) Capture/annotation (descriptive): injured − control microglial fraction of clean annotated cells, microglial log UMI and
    log genes; meta-regression of within-stratum H on Δ log UMI across laboratories.
(4) Population-wide vs universal: fraction of injured microglia below the control median / control 5th percentile of H."""
import os  # GLIA_* path variables (publication export)
import sys, importlib.util
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, dl, metareg, two_group, ci, LABS
spec = importlib.util.spec_from_file_location("cs02", f"{P}/analysis/discovery_s4/cellstate/02_cellstate.py"); cs = importlib.util.module_from_spec(spec); spec.loader.exec_module(cs)
CELLS = f"{P}/results/discovery_s4/cellstate/cells"; OUT = f"{P}/results/discovery_s4/stage4d"
VAL = {"Hsieh_UCSF": ("TBI_val", "GSE175430", "CCI 4 d, CD45+ scRNA"), "Newell_Iowa": ("TBI_val", "GSE328709", "TBI 7 d, sorted microglia scRNA")}
DISC = dict(LABS); cs.LABS.update(VAL)   # lab_effects labels the category from LABS

rows, animals, capt, univ = [], [], [], []


def per_lab(lab, cat, d):
    out = []
    dc = d[d.celltype == "Microglia"]
    for var in ["primary", "raw", "macro_excl"]:
        a = cs.axes(dc, "Microglia", var); A = cs.animal_table(a)
        if A.empty or "total" not in A: continue
        for r in cs.lab_effects(A, lab, "Microglia", var): r["cat"] = cat; out.append(r)
        animals.append(A.assign(lab=lab, cat=cat, variant=var))
        if var == "primary":
            hc = a.loc[~a.injured, "H"]; med, q05 = hc.median(), hc.quantile(.05)
            g = a.groupby("unit").agg(injured=("injured", "first"), below_med=("H", lambda h: (h < med).mean()), below_q05=("H", lambda h: (h < q05).mean()))
            univ.append(dict(lab=lab, cat=cat, inj_below_ctrl_median=g[g.injured].below_med.mean(), ctl_below_ctrl_median=g[~g.injured].below_med.mean(),
                             inj_below_ctrl_q05=g[g.injured].below_q05.mean(), ctl_below_ctrl_q05=g[~g.injured].below_q05.mean(),
                             min_inj_animal_below_median=g[g.injured].below_med.min(), max_inj_animal_below_median=g[g.injured].below_med.max()))
            m = dc.groupby("unit").agg(injured=("injured", "first"), lib=("log_lib", "mean"), ng=("log_ngenes", "mean"))
            e1 = two_group(m[m.injured].lib, m[~m.injured].lib); e2 = two_group(m[m.injured].ng, m[~m.injured].ng)
            capt.append(dict(lab=lab, cat=cat, d_log_umi=e1[0], d_log_umi_lo=ci(*e1)[0], d_log_umi_hi=ci(*e1)[1], d_log_genes=e2[0], d_log_genes_lo=ci(*e2)[0], d_log_genes_hi=ci(*e2)[1]))
    return out


# discovery laboratories (unchanged units)
for lab, (cat, S, _) in DISC.items():
    d = pd.read_csv(f"{CELLS}/{S}.tsv.gz", sep="\t", index_col=0); d = cs.units_primary(lab, d)
    rows += per_lab(lab, cat, d)
    # microglial fraction of clean annotated cells per unit
    fl = (pd.read_csv(f"{P}/results/discovery_s3_comparators/contamination/{S}/cell_flags.tsv.gz", sep="\t", index_col=0) if cat != "TBI"
          else pd.read_csv(f"{P}/results/contamination_v4/{S}/cell_flags.tsv.gz", sep="\t", index_col=0))
    fl = fl[(~fl.dbl.astype(bool)) & (~fl.ambiguous.astype(bool))]; fl["sample"] = fl["sample"].astype(str)
    u = d.drop_duplicates("sample").set_index("sample")[["unit", "injured"]]
    fl = fl[fl["sample"].isin(u.index)]; fl["unit"] = u.unit.reindex(fl["sample"]).values; fl["injured"] = u.injured.reindex(fl["sample"]).values
    f = fl.groupby("unit").agg(injured=("injured", "first"), mg=("celltype", lambda c: (c == "Microglia").mean()), unk=("celltype", lambda c: (c == "Unknown").mean()))
    e = two_group(f[f.injured].mg, f[~f.injured].mg); eu = two_group(f[f.injured].unk, f[~f.injured].unk)
    for c in capt:
        if c["lab"] == lab: c.update(d_mg_fraction=e[0], d_mg_fraction_lo=ci(*e)[0], d_mg_fraction_hi=ci(*e)[1], d_unknown_fraction=eu[0])
# validation laboratories (WT only; animal = sample)
for lab, (cat, S, desc) in VAL.items():
    try: d = pd.read_csv(f"{CELLS}/{S}.tsv.gz", sep="\t", index_col=0)
    except FileNotFoundError: print("missing", S); continue
    d = d[d.group.str.startswith("WT|")].copy(); d["unit"] = d["sample"]; d["injured"] = ~d.is_ctrl.astype(bool)
    rows += per_lab(lab, cat, d)

L = pd.DataFrame(rows); L.to_csv(f"{OUT}/cs_lab_effects_with_validation.tsv", sep="\t", index=False, float_format="%.4g")
pd.concat(animals).to_csv(f"{OUT}/cs_animals_with_validation.tsv.gz", sep="\t", index=False, float_format="%.4g")
pd.DataFrame(capt).to_csv(f"{OUT}/cs_capture_annotation.tsv", sep="\t", index=False, float_format="%.4g")
pd.DataFrame(univ).to_csv(f"{OUT}/cs_population_vs_universal.tsv", sep="\t", index=False, float_format="%.4g")

# (1) validation readings
vr = []
for var in ["primary", "raw", "macro_excl"]:
    for q in ["within", "lowR_H", "total", "composition", "top_H", "coupling"]:
        x = L[(L.cat == "TBI_val") & (L.variant == var) & (L.quantity == q)].dropna(subset=["est", "se"])
        if len(x) < 2: continue
        w = 1 / x.se**2; mu = (w * x.est).sum() / w.sum(); se = np.sqrt(1 / w.sum())
        rec = dict(variant=var, quantity=q, k=len(x), fe_est=mu, fe_lo=mu - 1.96 * se, fe_hi=mu + 1.96 * se, **{f"e_{l}": e for l, e in zip(x.lab, x.est)},
                   **{f"lo_{l}": v for l, v in zip(x.lab, x.lo)}, **{f"hi_{l}": v for l, v in zip(x.lab, x.hi)})
        if q in ("within", "lowR_H"): rec["reading"] = "validated" if (x.est < 0).all() and mu + 1.96 * se < 0 else "not validated"
        vr.append(rec)
V = pd.DataFrame(vr); V.to_csv(f"{OUT}/cs_validation_readings.tsv", sep="\t", index=False, float_format="%.4g")
# (2) original criterion (unchanged) on TBI k=4, and secondary k=6
cr = []
for var in ["primary", "raw", "macro_excl"]:
    for q in ["lowR_H", "within", "total", "composition"]:
        for lab_set, name in [(L.cat == "TBI", "TBI_k4_original"), (L.cat.isin(["TBI", "TBI_val"]), "TBI_plus_validation_k6_secondary"),
                              (L.cat.isin(["TBI", "TBI_val", "Ischaemia"]), "all_injury_k11_exploratory")]:
            x = L[lab_set & (L.variant == var) & (L.quantity == q)].dropna(subset=["est", "se"]); x = x[x.se > 0]
            if len(x) < 2: continue
            mu, lo, hi, p = dl(x.est.values, x.se.values); ns = int((np.sign(x.est) == np.sign(mu)).sum())
            rd = ("population-wide shift" if (lo > 0 or hi < 0) and ns >= 3 else "inconclusive") if q == "lowR_H" else ""
            cr.append(dict(set=name, variant=var, quantity=q, k=len(x), mean=mu, lo=lo, hi=hi, p=p, n_same_sign=ns, reading=rd))
C = pd.DataFrame(cr); C.to_csv(f"{OUT}/cs_criterion_reevaluation.tsv", sep="\t", index=False, float_format="%.4g")
# (3) capture meta-regression: within-stratum H on delta log UMI (discovery + validation labs)
cp = pd.DataFrame(capt); wq = L[(L.variant == "primary") & (L.quantity == "within")].set_index("lab")
cp = cp.set_index("lab").join(wq[["est", "se"]]).dropna(subset=["est", "se", "d_log_umi"])
mr = metareg(cp.est.values, cp.se.values, cp.d_log_umi.values)
pd.DataFrame([dict(k=len(cp), **mr)]).to_csv(f"{OUT}/cs_capture_metaregression.tsv", sep="\t", index=False, float_format="%.4g")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(V.round(3).to_string()); print(C[C.variant == "primary"].round(3).to_string()); print(pd.DataFrame(capt).round(3).to_string()); print(pd.DataFrame(univ).round(3).to_string()); print(mr)
