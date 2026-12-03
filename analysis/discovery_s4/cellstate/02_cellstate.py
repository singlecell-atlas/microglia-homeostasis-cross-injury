#!/usr/bin/env python3
"""
discovery_s4 / cellstate / 02 — animal-level cell-state architecture (plan: docs/analysis_plans/stage4a_analysis_plan.md, A).
Q12 decomposition of the homeostatic (H) shift into composition across reactive (R) strata and within-stratum change;
Q13 H in high-reactive cells and calibrated within-animal R-H coupling; Q14 stratum-specific shifts and unsupervised
clusters; Q15 reactive-high / homeostatic-low fractions over time; Q16 TBI vs ischaemia. The animal is the unit throughout.
Variants: primary (residualised), raw (unresidualised), ambientlight (secreted genes removed from R), macro_excl (microglia
with macrophage-panel score > control q95 removed). Inputs: results/discovery_s4/cellstate/cells/<study>.tsv.gz.
"""
import os  # GLIA_* path variables (publication export)
import re, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, dl, metareg, two_group, one_sample, ci, LABS

CELLS = f"{P}/results/discovery_s4/cellstate/cells"; OUT = f"{P}/results/discovery_s4/cellstate"
QS = [.20, .40, .60, .80, .95]; MINC = 10; MIN_STRATUM = 3
NULLS = [f"null{j:02d}" for j in range(1, 21)]


def units_primary(lab, d):
    """D80 primary-test animals: returns d restricted to the test, with columns unit, injured."""
    cat, S, _ = LABS[lab]
    if cat in ("Ischaemia", "StabWound"):
        tp = {"Dong": "24h", "LiP": "1d", "Ninkovic": "3d"}.get(lab)
        keep = d.is_ctrl | (d.timepoint == tp) if tp else np.ones(len(d), bool)
        d = d[keep].copy(); d["unit"] = d["sample"]
    else:
        test = {"Jha_Pitt": "LAB_Jha_Pitt", "Ji_Petretto": "LAB_Ji_Petretto", "Dietrich_Miami": "GSE290150_CCI_24h", "Yang_UCLA": "GSE180862_FPI_24h"}[lab]
        ss = pd.read_csv(f"{P}/results/discovery_s2_programs/clean/sample_scores_curated.tsv.gz", sep="\t", usecols=["test", "pseudobulk_id", "programme"])
        ids = set(ss[(ss.test == test) & (ss.programme == "homeo_microglia")].pseudobulk_id.str.split(r"\|\|").str[0])
        if lab == "Yang_UCLA":
            d = d[d.timepoint == "24h"].copy(); d["unit"] = fpi_unit(d)
        else:
            d = d[d["sample"].isin(ids)].copy(); d["unit"] = d["sample"]
    d["injured"] = ~d.is_ctrl.astype(bool)
    return d


def fpi_unit(d):
    can = pd.read_csv(f"{P}/metadata/canonical_sample_metadata_v1.tsv", sep="\t")[["sample", "sample_title"]].drop_duplicates()
    t = dict(zip(can["sample"], can.sample_title))
    inj = np.where(d.is_ctrl, "Control", "TBI")
    return [f"{tp}_{i}_{re.sub('[^0-9]', '', t[s])}" for tp, i, s in zip(d.timepoint, inj, d["sample"])]


def axes(d, ct, variant):
    s = "_raw" if variant == "raw" else ""
    if ct == "Microglia":
        if variant == "ambientlight": R = (d["dam_lipid_ambientlight"] + d["nfkb_cytokine_ambientlight"]) / 2
        else: R = (d["dam_lipid" + s] + d["nfkb_cytokine" + s]) / 2
        H = d["homeo_microglia" + s]
    else:
        R = d["reactive_astro_pan_ambientlight"] if variant == "ambientlight" else d["reactive_astro_pan" + s]
        H = d["homeo_astrocyte" + s]
    out = pd.DataFrame({"unit": d.unit.values, "injured": d.injured.values, "R": R.values, "H": H.values,
                        "cluster": d.cluster.astype(str).values}, index=d.index)
    for n in NULLS: out[n] = d[n + s].values
    if variant == "macro_excl" and ct == "Microglia" and "macrophage_panel" in d:
        thr = d.loc[~d.injured, "macrophage_panel"].quantile(.95); out = out[d["macrophage_panel"].values <= thr]
    return out


def animal_table(a):
    """per-animal quantities; strata cut points from pooled control cells of the test."""
    cuts = np.quantile(a.loc[~a.injured, "R"], QS); a = a.assign(k=np.searchsorted(cuts, a.R.values, side="right"))
    hq05 = np.quantile(a.loc[~a.injured, "H"], .05); rq95 = cuts[-1]
    rows = []
    for u, g in a.groupby("unit"):
        if len(g) < MINC: continue
        p = np.bincount(g.k, minlength=6) / len(g); m = np.array([g.H[g.k == k].mean() if (g.k == k).sum() > 0 else np.nan for k in range(6)])
        nk = np.bincount(g.k, minlength=6)
        rr = stats.spearmanr(g.R, g.H)[0]; rn = np.nanmean([stats.spearmanr(g.R, g[n])[0] for n in NULLS])
        rows.append(dict(unit=u, injured=bool(g.injured.iloc[0]), n=len(g), Hbar=g.H.mean(), Rbar=g.R.mean(),
                         lowR_H=g.H[g.k <= 1].mean() if (g.k <= 1).sum() >= MIN_STRATUM else np.nan,
                         top_H=m[5] if nk[5] >= MIN_STRATUM else np.nan, frac_Rhigh=float((g.R > rq95).mean()), frac_Hlow=float((g.H < hq05).mean()),
                         coupling=rr - rn, r_RH=rr, r_null=rn, **{f"p{k}": p[k] for k in range(6)},
                         **{f"m{k}": (m[k] if nk[k] >= MIN_STRATUM else np.nan) for k in range(6)}, **{f"mall{k}": m[k] for k in range(6)}))
    A = pd.DataFrame(rows)
    if A.empty or A.injured.sum() < 2 or (~A.injured).sum() < 2: return A
    ctl = A[~A.injured]
    for i, r in A.iterrows():
        ref = ctl[ctl.unit != r.unit] if not r.injured else ctl
        pk = ref[[f"p{k}" for k in range(6)]].mean().values; mk = ref[[f"mall{k}" for k in range(6)]].mean().values
        pi_ = r[[f"p{k}" for k in range(6)]].values.astype(float); mi = r[[f"mall{k}" for k in range(6)]].values.astype(float)
        A.loc[i, "total"] = r.Hbar - ref.Hbar.mean()
        A.loc[i, "composition"] = np.nansum(pi_ * mk) - np.nansum(pk * mk)
        A.loc[i, "within"] = np.nansum(np.where(pi_ > 0, pi_ * (mi - mk), 0.0))
    return A


def lab_effects(A, lab, ct, variant):
    inj, ctl = A[A.injured], A[~A.injured]; rows = []
    def add(q, e, s, df, kind="two_group"):
        lo, hi = ci(e, s, df); rows.append(dict(lab=lab, cat=LABS[lab][0], celltype=ct, variant=variant, quantity=q, est=e, se=s, df=df, lo=lo, hi=hi,
                                               n_inj=len(inj), n_ctl=len(ctl), kind=kind))
    for q in ["total", "composition", "within", "Hbar", "Rbar", "lowR_H", "frac_Rhigh", "frac_Hlow", "coupling"]:
        add(q, *two_group(inj[q], ctl[q]))
    add("top_H", *two_group(inj.top_H, ctl.Hbar))
    for k in range(6): add(f"stratum{k}_H", *two_group(inj[f"m{k}"], ctl[f"m{k}"]))
    add("coupling_injured", *one_sample(inj.coupling), kind="one_sample")
    add("p_top_injured", inj.p5.mean(), np.nan, np.nan, kind="descriptive")
    return rows


def cluster_effects(a, lab, ct):
    rows = []; tot = a.groupby("unit").size(); a = a[a.unit.isin(tot[tot >= MINC].index)]
    inj = a.groupby("unit").injured.first()
    for c, g in a.groupby("cluster"):
        if len(g) < .05 * len(a): continue
        n = g.groupby("unit").size().reindex(tot.index).fillna(0).loc[inj.index]; N = tot.loc[inj.index]
        lf = np.log((n + .5) / (N - n + .5)); e = two_group(lf[inj], lf[~inj])
        hm = g.groupby("unit").H.agg(["mean", "size"]); hm = hm[hm["size"] >= MIN_STRATUM]["mean"]
        h = two_group(hm[hm.index.isin(inj[inj].index)], hm[hm.index.isin(inj[~inj].index)])
        rows.append(dict(lab=lab, celltype=ct, cluster=c, frac_cells=len(g) / len(a), frac_ctl=float(n[~inj].sum() / N[~inj].sum()), frac_inj=float(n[inj].sum() / N[inj].sum()),
                         logit_abund_est=e[0], logit_abund_lo=ci(*e)[0], logit_abund_hi=ci(*e)[1], H_shift=h[0], H_lo=ci(*h)[0], H_hi=ci(*h)[1],
                         R_mean_inj=g.R[g.injured].mean(), H_mean_all=g.H.mean()))
    return rows


def readings(M):
    """apply the pre-specified readings to the category meta table (one row per cat x celltype x variant x quantity)."""
    out = []
    for (ct, var), g in M.groupby(["celltype", "variant"]):
        for cat in ["TBI", "Ischaemia"]:
            x = g[g.cat == cat].set_index("quantity")
            if "lowR_H" not in x.index: continue
            low, top, tot = x.loc["lowR_H"], x.loc["top_H"], x.loc["total"]
            if low.lo > 0 or low.hi < 0:
                if low.n_same_sign >= 3: r12 = "population-wide shift"
                else: r12 = "inconclusive (CI excludes 0 but < 3 labs same sign)"
            elif low.lo >= -.2 and low.hi <= .2 and (top.lo > 0 or top.hi < 0): r12 = "restricted to reactive states"
            else: r12 = "inconclusive"
            share = x.loc["composition", "mean"] / tot["mean"] if (tot.lo > 0 or tot.hi < 0) else np.nan
            out.append(dict(celltype=ct, variant=var, cat=cat, Q12=r12, composition_share=share, Q13_retained=bool(top.lo > -.5), Q13_reduced=bool(top.hi < 0),
                            coupling_injured=x.loc["coupling_injured", "mean"], coupling_lo=x.loc["coupling_injured", "lo"], coupling_hi=x.loc["coupling_injured", "hi"],
                            Q14_artefact=bool(x.loc["stratum5_H", "hi"] < 0 and any(x.loc[f"stratum{k}_H", "lo"] > 0 for k in range(5)))))
    return pd.DataFrame(out)


def main():
    lab_rows, clus_rows, animals = [], [], []
    for lab, (cat, S, _) in LABS.items():
        try: d = pd.read_csv(f"{CELLS}/{S}.tsv.gz", sep="\t", index_col=0)
        except FileNotFoundError: print("missing", S); continue
        d = units_primary(lab, d)
        for ct in ["Microglia", "Astrocyte"]:
            dc = d[d.celltype == ct]
            if dc.empty: continue
            for var in ["primary", "raw", "ambientlight", "macro_excl"]:
                if var == "macro_excl" and ct != "Microglia": continue
                a = axes(dc, ct, var); A = animal_table(a)
                if A.empty or "total" not in A: print(f"{lab} {ct} {var}: too few animals"); continue
                lab_rows += lab_effects(A, lab, ct, var)
                animals.append(A.assign(lab=lab, cat=cat, celltype=ct, variant=var))
                if var == "primary": clus_rows += cluster_effects(a, lab, ct)
    L = pd.DataFrame(lab_rows); L.to_csv(f"{OUT}/cellstate_lab_effects.tsv", sep="\t", index=False)
    pd.concat(animals).to_csv(f"{OUT}/cellstate_animals.tsv.gz", sep="\t", index=False)
    pd.DataFrame(clus_rows).to_csv(f"{OUT}/cellstate_clusters.tsv", sep="\t", index=False)
    mrows = []
    for (ct, var, q), g in L[L.kind != "descriptive"].groupby(["celltype", "variant", "quantity"]):
        g = g.dropna(subset=["est", "se"]); g = g[g.se > 0]
        for cat in ["TBI", "Ischaemia"]:
            gc = g[g.cat == cat]
            if len(gc) < 2: continue
            mu, lo, hi, p = dl(gc.est.values, gc.se.values)
            mrows.append(dict(celltype=ct, variant=var, quantity=q, cat=cat, k=len(gc), mean=mu, lo=lo, hi=hi, p=p, n_same_sign=int((np.sign(gc.est) == np.sign(mu)).sum()),
                              **{f"e_{l}": e for l, e in zip(gc.lab, gc.est)}))
        gg = g[g.cat.isin(["TBI", "Ischaemia"])]
        mr = metareg(gg.est.values, gg.se.values, (gg.cat == "Ischaemia").astype(float).values)
        mrows.append(dict(celltype=ct, variant=var, quantity=q, cat="Delta_isc_minus_tbi", k=len(gg), mean=mr["delta"], lo=mr["d_lo"], hi=mr["d_hi"], p=mr["d_p"]))
    M = pd.DataFrame(mrows); M.to_csv(f"{OUT}/cellstate_category_meta.tsv", sep="\t", index=False)
    Rd = readings(M); Rd.to_csv(f"{OUT}/cellstate_readings.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); print(Rd.to_string())
    key = M[(M.variant == "primary") & M.quantity.isin(["total", "composition", "within", "lowR_H", "top_H", "coupling_injured", "frac_Rhigh"])]
    print(key[["celltype", "quantity", "cat", "k", "mean", "lo", "hi", "n_same_sign"]].round(3).to_string())


if __name__ == "__main__":
    main()
