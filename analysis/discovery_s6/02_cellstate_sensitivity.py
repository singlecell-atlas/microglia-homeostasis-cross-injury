#!/usr/bin/env python3
"""discovery_s6 / 02 (D90 post-review plan docs/analysis_plans/stage6_post_review_analysis_plan.md, families A, B and D1).
POST-REVIEW SENSITIVITY, designed after the effect direction was known; the primary estimates are unchanged and stay primary.
Every specification of the plan is computed and written, whatever its result.

Reuses the canonical per-cell tables (results/discovery_s4/cellstate/cells), units (02_cellstate.units_primary; WT arms for the
two corroboration laboratories, as 04_validation_capture.py) and effect/meta functions (common.two_group, common.dl).
Self-check: the generalized decomposition with the primary strata must reproduce the canonical laboratory 'within' estimates.
Outputs: results/discovery_s6/*.tsv"""
import os  # GLIA_* path variables (publication export)
import importlib.util, sys
import numpy as np, pandas as pd
from scipy import stats
P = os.environ.get("GLIA_REPO_ROOT", "."); sys.path.insert(0, f"{P}/analysis/discovery_s4")
from common import dl, two_group, ci, LABS
spec = importlib.util.spec_from_file_location("cs02", f"{P}/analysis/discovery_s4/cellstate/02_cellstate.py"); cs = importlib.util.module_from_spec(spec); spec.loader.exec_module(cs)
CELLS = f"{P}/results/discovery_s4/cellstate/cells"; OUT = f"{P}/results/discovery_s6"
MINC, MIN_STRATUM = cs.MINC, cs.MIN_STRATUM
VAL = {"Hsieh_UCSF": ("TBI_val", "GSE175430"), "Newell_Iowa": ("TBI_val", "GSE328709")}
ALL = {lab: (v[0], v[1]) for lab, v in LABS.items()}; ALL.update(VAL)
COV5 = ["nfkb_cytokine", "dam_lipid", "ifn_type1", "mhc2_antigen", "proliferation"]


# ---------------------------------------------------------------- meta-analysis helpers (D1)
def tau2_est(y, v, method):
    k = len(y); w = 1 / v; mu_f = np.sum(w * y) / np.sum(w); Q = np.sum(w * (y - mu_f) ** 2)
    if method == "DL":
        return max(0.0, (Q - (k - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w))), Q
    if method == "PM":
        f = lambda t: np.sum((y - np.sum(y / (v + t)) / np.sum(1 / (v + t))) ** 2 / (v + t)) - (k - 1)
        if f(0) <= 0: return 0.0, Q
        lo, hi = 0.0, 1.0
        while f(hi) > 0: hi *= 2
        for _ in range(200):
            m = (lo + hi) / 2; lo, hi = (m, hi) if f(m) > 0 else (lo, m)
        return (lo + hi) / 2, Q
    if method == "REML":
        t = max(0.0, tau2_est(y, v, "DL")[0])
        for _ in range(1000):
            w = 1 / (v + t); mu = np.sum(w * y) / np.sum(w)
            tn = max(0.0, np.sum(w ** 2 * ((y - mu) ** 2 - v)) / np.sum(w ** 2) + 1 / np.sum(w))
            if abs(tn - t) < 1e-10: t = tn; break
            t = tn
        return t, Q
    raise ValueError(method)


def meta(y, se, method="DL"):
    y = np.asarray(y, float); v = np.asarray(se, float) ** 2; k = len(y)
    t2, Q = tau2_est(y, v, method); w = 1 / (v + t2); mu = np.sum(w * y) / np.sum(w)
    hk = max(np.sqrt(np.sum(w * (y - mu) ** 2) / ((k - 1) * np.sum(w))), 1e-12); tq = stats.t.ppf(.975, k - 1)
    I2 = max(0.0, (Q - (k - 1)) / Q) if Q > 0 else 0.0
    pi = (mu - stats.t.ppf(.975, k - 2) * np.sqrt(t2 + hk ** 2), mu + stats.t.ppf(.975, k - 2) * np.sqrt(t2 + hk ** 2)) if k >= 3 else (np.nan, np.nan)
    fe_w = 1 / v; fe = np.sum(fe_w * y) / np.sum(fe_w); fe_se = np.sqrt(1 / np.sum(fe_w))
    return dict(k=k, mean=mu, lo=mu - tq * hk, hi=mu + tq * hk, tau2=t2, tau=np.sqrt(t2), Q=Q, Q_p=stats.chi2.sf(Q, k - 1), I2=I2,
                pi_lo=pi[0], pi_hi=pi[1], fe_mean=fe, fe_lo=fe - 1.96 * fe_se, fe_hi=fe + 1.96 * fe_se)


# ---------------------------------------------------------------- data
def load(lab):
    cat, S = ALL[lab]
    d = pd.read_csv(f"{CELLS}/{S}.tsv.gz", sep="\t", index_col=0); d = d[d.celltype == "Microglia"]
    if lab in VAL:
        d = d[d.group.str.startswith("WT|")].copy(); d["unit"] = d["sample"]; d["injured"] = ~d.is_ctrl.astype(bool)
    else:
        d = cs.units_primary(lab, d)
    n = d.groupby("unit").size(); d = d[d.unit.isin(n[n >= MINC].index)].copy()
    d["R"] = (d.dam_lipid + d.nfkb_cytokine) / 2; d["H"] = d.homeo_microglia
    return cat, d


# ---------------------------------------------------------------- generalized decomposition (identical algebra to 02_cellstate.animal_table)
def decomp(d, k, K, low):
    rows = []
    for u, g in d.groupby("unit"):
        kk = k[g.index]; h = g.H.values; n = np.bincount(kk, minlength=K)
        m = np.array([h[kk == j].mean() if n[j] > 0 else np.nan for j in range(K)])
        lw = low[g.index]
        rows.append(dict(unit=u, injured=bool(g.injured.iloc[0]), n=len(g), Hbar=h.mean(), lowR_H=h[lw].mean() if lw.sum() >= MIN_STRATUM else np.nan,
                         top_H=m[K - 1] if n[K - 1] >= MIN_STRATUM else np.nan, p=n / len(g), m=m, nk=n))
    A = pd.DataFrame(rows); ctl = A[~A.injured]
    for i, r in A.iterrows():
        ref = ctl[ctl.unit != r.unit] if not r.injured else ctl
        pk = np.mean(np.stack(ref.p.values), 0); mk = np.nanmean(np.stack(ref.m.values), 0)
        A.loc[i, "total"] = r.Hbar - ref.Hbar.mean()
        A.loc[i, "composition"] = np.nansum(r.p * mk) - np.nansum(pk * mk)
        A.loc[i, "within"] = np.nansum(np.where(r.p > 0, r.p * (r.m - mk), 0.0))
        A.loc[i, "remainder_identity"] = np.nansum(pk * mk) - ref.apply(lambda q: np.nansum(q.p * q.m), axis=1).mean()
    A["remainder"] = A.total - (A.within + A.composition)
    return A


def cuts_from(x, ctl, qs):
    return np.quantile(x[ctl], qs)


def lab_rows(A, lab, cat, family, spec_, qs=("total", "composition", "within", "lowR_H", "top_H")):
    inj, ctl = A[A.injured], A[~A.injured]; out = []
    for q in qs:
        b = ctl.Hbar if q == "top_H" else ctl[q]
        e, s, df = two_group(inj[q], b); lo, hi = ci(e, s, df)
        out.append(dict(family=family, spec=spec_, lab=lab, cat=cat, quantity=q, est=e, se=s, df=df, lo=lo, hi=hi, n_inj=len(inj), n_ctl=len(ctl)))
    return out


def surface(d, cov, ctl_mask, fit_mask):
    """OLS of H on [1, x, x^2] fitted to fit_mask cells; returns residual H - Hhat for all cells."""
    X = d[cov].values; D = np.column_stack([np.ones(len(d)), X, X ** 2])
    beta, *_ = np.linalg.lstsq(D[fit_mask], d.H.values[fit_mask], rcond=None)
    return d.H.values - D @ beta


def continuous(d, cov, restrict=None):
    """animal mean residual from the control surface; control animals use a surface fitted without their own cells."""
    ctl = ~d.injured.values; res = pd.Series(np.nan, index=d.index)
    res[d.injured.values] = surface(d, cov, ctl, ctl)[d.injured.values]
    for u in d.unit[ctl].unique():
        mu_ = (d.unit == u).values; res[mu_] = surface(d, cov, ctl, ctl & ~mu_)[mu_]
    if restrict is not None: res[~restrict] = np.nan
    A = d.assign(res=res).groupby("unit").agg(injured=("injured", "first"), within=("res", "mean"), n_in=("res", lambda x: x.notna().sum())).reset_index()
    return A


def main():
    S_rows, B1, B2, B2h, B4, B5, A3diag = [], [], [], [], [], [], []
    check = []
    canon = pd.read_csv(f"{P}/results/discovery_s4/cellstate/cellstate_lab_effects.tsv", sep="\t")
    canon_v = pd.read_csv(f"{P}/results/discovery_s4/stage4d/cs_lab_effects_with_validation.tsv", sep="\t")
    for lab in ALL:
        cat, d = load(lab); ctl = ~d.injured.values
        q40 = np.quantile(d.R[ctl], .40); low_primary = pd.Series(d.R.values < q40, index=d.index)
        # --- primary (self-check) and B3 binnings on primary R
        Rz = (d.R - d.R[ctl].mean()) / d.R[ctl].std(ddof=1)
        schemes = {"primary_6strata_q20-40-60-80-95": (d.R, [.20, .40, .60, .80, .95]),
                   "B3i_quintiles_5strata": (d.R, [.2, .4, .6, .8]), "B3ii_deciles_10strata": (d.R, list(np.arange(.1, 1, .1))),
                   "B3iii_tertiles_3strata": (d.R, [1 / 3, 2 / 3]), "B3iv_primary_plus_q99_7strata": (d.R, [.20, .40, .60, .80, .95, .99])}
        for name, (x, qs) in schemes.items():
            c = cuts_from(x.values, ctl, qs); k = pd.Series(np.searchsorted(c, x.values, side="right"), index=d.index)
            A = decomp(d, k, len(qs) + 1, low_primary); S_rows += lab_rows(A, lab, cat, "B3_binning" if name.startswith("B3") else "primary", name)
            if name.startswith("primary"):
                ref = (canon if lab not in VAL else canon_v)
                ref = ref[(ref.lab == lab) & (ref.celltype == "Microglia") & (ref.variant == "primary") & (ref.quantity == "within")].est.iloc[0]
                inj, ct_ = A[A.injured], A[~A.injured]
                check.append(dict(lab=lab, within_recomputed=inj.within.mean() - ct_.within.mean(), within_canonical=ref))
                for _, r in A.iterrows():
                    B1.append(dict(lab=lab, cat=cat, unit=r.unit, injured=r.injured, n_cells=r.n, **{f"n_stratum{j+1}": int(r.nk[j]) for j in range(6)},
                                   n_empty_strata=int((r.nk == 0).sum()), n_sparse_strata_lt3=int(((r.nk > 0) & (r.nk < 3)).sum()), total=r.total, composition=r.composition,
                                   within=r.within, remainder=r.remainder))
                B5.append(dict(lab=lab, cat=cat, max_abs_remainder=float(A.remainder.abs().max()), max_abs_identity_error=float((A.remainder - A.remainder_identity).abs().max())))
                if lab == "Jha_Pitt":
                    inj = A[A.injured].sort_values("total").reset_index(drop=True); ex = inj.iloc[(len(inj) - 1) // 2]
                    ctlA = A[~A.injured]; pk = np.mean(np.stack(ctlA.p.values), 0); mk = np.nanmean(np.stack(ctlA.m.values), 0)
                    for j in range(6):
                        B4.append(dict(unit=ex.unit, stratum=j + 1, p_animal=ex.p[j], mean_H_animal=ex.m[j], n_cells_animal=int(ex.nk[j]), p_ref=pk[j], mean_H_ref=mk[j],
                                       within_term=(ex.p[j] * (ex.m[j] - mk[j]) if ex.p[j] > 0 else 0.0), composition_term=(ex.p[j] - pk[j]) * mk[j]))
                    B4.append(dict(unit=ex.unit, stratum="sum", within_term=ex.within, composition_term=ex.composition, mean_H_animal=ex.Hbar, mean_H_ref=ctlA.Hbar.mean(),
                                   total=ex.total, remainder=ex.remainder))
                # B2 distributions / overlap
                topc = c[-1]; bins = np.linspace(np.quantile(d.R, .001), np.quantile(d.R, .999), 61)
                hi_, _ = np.histogram(d.R[~ctl], bins, density=True); hc_, _ = np.histogram(d.R[ctl], bins, density=True)
                ovl = float(np.sum(np.minimum(hi_, hc_)) * np.diff(bins)[0])
                per = d.assign(top=d.R.values > topc).groupby("unit").agg(injured=("injured", "first"), top=("top", "mean"))
                B2.append(dict(lab=lab, cat=cat, R_overlap_coefficient=ovl, frac_inj_cells_top=float((d.R[~ctl] > topc).mean()), frac_ctl_cells_top=float((d.R[ctl] > topc).mean()),
                               min_inj_animal_frac_top=per[per.injured].top.min(), max_inj_animal_frac_top=per[per.injured].top.max(),
                               mean_H_top_inj=float(d.H[(~ctl) & (d.R.values > topc)].mean()), mean_H_top_ctl=float(d.H[ctl & (d.R.values > topc)].mean()),
                               n_top_ctl_cells=int((ctl & (d.R.values > topc)).sum()), n_top_inj_cells=int(((~ctl) & (d.R.values > topc)).sum())))
                for j in range(60):
                    B2h.append(dict(lab=lab, bin_left=bins[j], bin_right=bins[j + 1], density_injured=hi_[j], density_control=hc_[j], top_cut=topc))
        # B3v equal-width bins on control-standardized R
        k = pd.Series(np.searchsorted([-1, 0, 1, 2, 3], Rz.values, side="right"), index=d.index)
        S_rows += lab_rows(decomp(d, k, 6, low_primary), lab, cat, "B3_binning", "B3v_equalwidth_Rz_edges-1,0,1,2,3")
        # --- A1 separate axes
        for ax in ["nfkb_cytokine", "dam_lipid"]:
            dd = d.copy(); dd["R"] = d[ax]; c = cuts_from(dd.R.values, ctl, cs.QS); k = pd.Series(np.searchsorted(c, dd.R.values, side="right"), index=d.index)
            low = pd.Series(dd.R.values < np.quantile(dd.R[ctl], .40), index=d.index)
            S_rows += lab_rows(decomp(dd, k, 6, low), lab, cat, "A1_separate_axis", f"A1_{ax}_only")
        # --- A2 joint 3x3
        cn = cuts_from(d.nfkb_cytokine.values, ctl, [1 / 3, 2 / 3]); cd = cuts_from(d.dam_lipid.values, ctl, [1 / 3, 2 / 3])
        k = pd.Series(3 * np.searchsorted(cn, d.nfkb_cytokine.values, side="right") + np.searchsorted(cd, d.dam_lipid.values, side="right"), index=d.index)
        S_rows += lab_rows(decomp(d, k, 9, low_primary), lab, cat, "A2_joint_strata", "A2_nfkb_x_dam_tertiles_9strata", qs=("total", "composition", "within", "top_H"))
        # --- A3 continuous
        have5 = all(c_ in d and d[c_].notna().all() for c_ in COV5)
        for name, cov in [("A3a_R_continuous", ["R"]), ("A3b_nfkb_dam", ["nfkb_cytokine", "dam_lipid"]), ("A3c_five_axis", COV5)]:
            if not all(c_ in d and d[c_].notna().all() for c_ in cov):
                S_rows.append(dict(family="A3_continuous", spec=name, lab=lab, cat=cat, quantity="within", est=np.nan, note="NOT RUN: covariate program missing")); continue
            A = continuous(d, cov); S_rows += lab_rows(A, lab, cat, "A3_continuous", name, qs=("within",))
        if have5:
            Xc = d.loc[ctl, COV5].values; Xi = d.loc[~ctl, COV5].values; mu = Xc.mean(0); Si = np.linalg.pinv(np.cov(Xc, rowvar=False))
            dc = np.einsum("ij,jk,ik->i", Xc - mu, Si, Xc - mu); di = np.einsum("ij,jk,ik->i", Xi - mu, Si, Xi - mu); thr = np.quantile(dc, .99)
            inside = pd.Series(True, index=d.index); inside[~ctl] = di <= thr; inside[ctl] = dc <= thr
            A = continuous(d, COV5, restrict=inside.values); S_rows += lab_rows(A, lab, cat, "A3_continuous", "A3d_five_axis_overlap_restricted", qs=("within",))
            vif = {}
            for j, c_ in enumerate(COV5):
                o = np.delete(Xc, j, 1); D = np.column_stack([np.ones(len(o)), o]); b, *_ = np.linalg.lstsq(D, Xc[:, j], rcond=None)
                r2 = 1 - np.var(Xc[:, j] - D @ b) / np.var(Xc[:, j]); vif[f"VIF_{c_}"] = 1 / max(1e-12, 1 - r2)
            rc = pd.DataFrame(Xc, columns=COV5).corr("spearman"); ri = pd.DataFrame(Xi, columns=COV5).corr("spearman")
            A3diag.append(dict(lab=lab, cat=cat, frac_inj_cells_in_control_support=float((di <= thr).mean()), frac_ctl_cells_in_support=float((dc <= thr).mean()), **vif,
                               max_abs_spearman_ctl=float(np.abs(rc.values[np.triu_indices(5, 1)]).max()), max_abs_spearman_inj=float(np.abs(ri.values[np.triu_indices(5, 1)]).max()),
                               rho_nfkb_dam_ctl=rc.loc["nfkb_cytokine", "dam_lipid"], rho_nfkb_dam_inj=ri.loc["nfkb_cytokine", "dam_lipid"]))
        print(lab, "done", flush=True)
    L = pd.DataFrame(S_rows); L.to_csv(f"{OUT}/s6_lab_effects.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(check).to_csv(f"{OUT}/s6_selfcheck_primary.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(B1).to_csv(f"{OUT}/s6_B1_cells_per_animal_stratum.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(B2).to_csv(f"{OUT}/s6_B2_overlap.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(B2h).to_csv(f"{OUT}/s6_B2_R_densities.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(B4).to_csv(f"{OUT}/s6_B4_worked_example.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(B5).to_csv(f"{OUT}/s6_B5_remainder.tsv", sep="\t", index=False, float_format="%.3g")
    pd.DataFrame(A3diag).to_csv(f"{OUT}/s6_A3_diagnostics.tsv", sep="\t", index=False, float_format="%.4g")
    # category summaries for every specification (DL + HK, unchanged rule)
    crow = []
    for (fam, sp_, q), g in L.dropna(subset=["est", "se"]).groupby(["family", "spec", "quantity"]):
        g = g[g.se > 0]
        for cat, sel in [("TBI", g.cat == "TBI"), ("Ischaemia", g.cat == "Ischaemia"), ("TBI_val", g.cat == "TBI_val"), ("TBI_plus_val_secondary", g.cat.isin(["TBI", "TBI_val"]))]:
            x = g[sel]
            if len(x) < 2: continue
            mu, lo, hi, p = dl(x.est.values, x.se.values)
            crow.append(dict(family=fam, spec=sp_, quantity=q, cat=cat, k=len(x), mean=mu, lo=lo, hi=hi, p=p, n_neg=int((x.est < 0).sum()),
                             n_ci_below0=int((x.hi < 0).sum()), **{f"e_{l}": e for l, e in zip(x.lab, x.est)}))
    C = pd.DataFrame(crow); C.to_csv(f"{OUT}/s6_category_summaries.tsv", sep="\t", index=False, float_format="%.5g")
    # D1: LOLO and heterogeneity on the canonical primary laboratory estimates
    base = canon[(canon.celltype == "Microglia") & (canon.variant == "primary")][["lab", "cat", "quantity", "est", "se"]]
    vv = canon_v[(canon_v.cat == "TBI_val") & (canon_v.variant == "primary")][["lab", "cat", "quantity", "est", "se"]]
    E = pd.concat([base, vv]); drow, lrow = [], []
    for q in ["within", "lowR_H", "total", "composition"]:
        for name, cats in [("TBI_k4", ["TBI"]), ("Ischaemia_k5", ["Ischaemia"]), ("TBI_val_k2", ["TBI_val"]), ("TBI_plus_val_k6_secondary", ["TBI", "TBI_val"])]:
            x = E[(E.quantity == q) & E.cat.isin(cats)].dropna(); x = x[x.se > 0]
            for m in ["DL", "REML", "PM"]:
                drow.append(dict(quantity=q, set=name, method=m, **meta(x.est.values, x.se.values, m)))
            if len(x) >= 3:
                for i in range(len(x)):
                    y = x.drop(x.index[i])
                    for m in ["DL", "REML"]:
                        r = meta(y.est.values, y.se.values, m); lrow.append(dict(quantity=q, set=name, left_out=x.lab.iloc[i], method=m, k=r["k"], mean=r["mean"], lo=r["lo"], hi=r["hi"],
                                                                                 n_neg=int((y.est < 0).sum())))
    pd.DataFrame(drow).to_csv(f"{OUT}/s6_D1_heterogeneity.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(lrow).to_csv(f"{OUT}/s6_D1_leave_one_lab_out.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    print(pd.DataFrame(check).round(4).to_string())
    print(C[(C.quantity == "within") & C.cat.isin(["TBI", "Ischaemia"])][["spec", "cat", "k", "mean", "lo", "hi", "n_neg"]].round(2).to_string())


if __name__ == "__main__":
    main()
