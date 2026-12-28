#!/usr/bin/env python3
"""Supplementary Figure 8. Sensitivity of the within-stratum microglial homeostatic (H-score) estimate (post-review analyses,
D90 plan docs/analysis_plans/stage6_post_review_analysis_plan.md; designed after the effect direction was known).
Sources: results/discovery_s6/s6_category_summaries.tsv (every specification, DL + Hartung-Knapp), s6_D1_leave_one_lab_out.tsv,
s6_D1_heterogeneity.tsv, s6_lab_effects.tsv (primary laboratory estimates; corroboration labs).
a  category within-stratum estimate for every reactivity definition, binning and continuous adjustment (TBI k = 4, ischemia k = 5);
b  leave-one-laboratory-out (DL/HK);
c  laboratory estimates with the category mean (DL, REML, Paule-Mandel tau^2; HK intervals) and the 95% prediction interval;
   corroboration laboratories pooled by fixed effect (as published) and by random effects."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start(); R6 = RES / "discovery_s6"
SPEC = [("primary_6strata_q20-40-60-80-95", "Primary: R = mean(NF-κB, DAM), 6 strata"), ("A1_nfkb_cytokine_only", "R = NF-κB/cytokine only"), ("A1_dam_lipid_only", "R = DAM/lipid only"),
        ("A2_nfkb_x_dam_tertiles_9strata", "NF-κB × DAM tertiles (9 strata)"), ("A3a_R_continuous", "Continuous: R"), ("A3b_nfkb_dam", "Continuous: NF-κB + DAM"),
        ("A3c_five_axis", "Continuous: 5 axes (+IFN, MHC-II, prolif.)"), ("A3d_five_axis_overlap_restricted", "5 axes, control-support cells only"),
        ("B3i_quintiles_5strata", "Quintiles (5 strata)"), ("B3ii_deciles_10strata", "Deciles (10 strata)"), ("B3iii_tertiles_3strata", "Tertiles (3 strata)"),
        ("B3iv_primary_plus_q99_7strata", "Primary + 99th percentile (7 strata)"), ("B3v_equalwidth_Rz_edges-1,0,1,2,3", "Equal-width R bins (6 strata)")]
C = pd.read_csv(R6 / "s6_category_summaries.tsv", sep="\t"); C = C[(C.quantity == "within") & C.cat.isin(["TBI", "Ischaemia"])]
fig = plt.figure(figsize=(W2, 205 * MM))
ax = fig.add_axes([0.36, 0.585, 0.30, 0.375]); label(ax, "a", dx=-1.12)
y = np.arange(len(SPEC))[::-1]; rows = []
for yi, (k, lab) in zip(y, SPEC):
    for cat, off in [("TBI", 0.17), ("Ischaemia", -0.17)]:
        r = C[(C.spec == k) & (C.cat == cat)].iloc[0]; ci(ax, r["mean"], yi + off, r.lo, r.hi, c(cat), ms=2.5); rows.append(dict(spec=k, label=lab, cat=cat, k=r.k, mean=r["mean"], lo=r.lo, hi=r.hi, n_neg=r.n_neg))
zero(ax); ax.set_yticks(y); ax.set_yticklabels([s[1] for s in SPEC], fontsize=7); ax.set_xlabel("Within-stratum H-score shift\n(control-cell SD; category mean, 95% CI)")
ax.axhline(y[0] - 0.5, color="#DDDDDD", lw=0.5); ax.plot([], [], "o", color=c("TBI"), label="TBI (4 labs)"); ax.plot([], [], "o", color=c("Ischaemia"), label="Ischemia (5 labs)")
ax.legend(frameon=False, fontsize=7, loc="lower left", bbox_to_anchor=(-0.4, 1.0), ncol=2, handletextpad=0.2)
Lo = pd.read_csv(R6 / "s6_D1_leave_one_lab_out.tsv", sep="\t"); Lo = Lo[(Lo.quantity == "within") & (Lo.method == "DL") & Lo.set.isin(["TBI_k4", "Ischaemia_k5"])]
H = pd.read_csv(R6 / "s6_D1_heterogeneity.tsv", sep="\t")
ax = fig.add_axes([0.80, 0.585, 0.18, 0.375]); label(ax, "b", dx=-0.9)
lab_, est, lo, hi, col = [], [], [], [], []
for s, cat in [("TBI_k4", "TBI"), ("Ischaemia_k5", "Ischaemia")]:
    a = H[(H.quantity == "within") & (H.set == s) & (H.method == "DL")].iloc[0]; lab_.append(f"All {a.k} labs"); est.append(a["mean"]); lo.append(a.lo); hi.append(a.hi); col.append(c(cat))
    for r in Lo[Lo.set == s].itertuples(): lab_.append(f"without {LABN[r.left_out]}"); est.append(r.mean); lo.append(r.lo); hi.append(r.hi); col.append(c(cat))
forest(ax, lab_, est, lo, hi, col); ax.set_xlabel("Within-stratum shift\n(control-cell SD)")
LoD = Lo.assign(lab_display=Lo.left_out.map(LABN))
L = pd.read_csv(R6 / "s6_lab_effects.tsv", sep="\t"); L = L[(L.spec == "primary_6strata_q20-40-60-80-95") & (L.quantity == "within")]
ax = fig.add_axes([0.36, 0.065, 0.62, 0.43]); label(ax, "c", dx=-0.54)
yl, yt, k = [], [], 0; prow = []
for cat, s in [("TBI", "TBI_k4"), ("Ischaemia", "Ischaemia_k5"), ("TBI_val", "TBI_val_k2")]:
    g = L[L.cat == cat]
    for r in g.itertuples():
        ci(ax, r.est, k, r.lo, r.hi, c(cat) if cat != "TBI_val" else c("HeldOut"), ms=2.5); yl.append(k); yt.append(LABN[r.lab]); k -= 1
    for m, mk in [("DL", "D"), ("REML", "s"), ("PM", "^")]:
        a = H[(H.quantity == "within") & (H.set == s) & (H.method == m)].iloc[0]
        ci(ax, a["mean"], k, a.lo, a.hi, "#333333", marker=mk, ms=3); prow.append(dict(set=s, method=m, **{q: a[q] for q in ["k", "mean", "lo", "hi", "tau2", "I2", "Q", "pi_lo", "pi_hi", "fe_mean", "fe_lo", "fe_hi"]}))
        if m == "DL" and np.isfinite(a.pi_lo): ax.plot([a.pi_lo, a.pi_hi], [k - 0.3, k - 0.3], color="#999999", lw=2.2, alpha=0.5, solid_capstyle="butt")
        yl.append(k); yt.append(f"{CATN[cat] if cat != 'TBI_val' else 'Corroboration'} {m}" + (f" (I² = {a.I2:.2f})" if m == "DL" else "")); k -= 1
    if cat == "TBI_val":
        ci(ax, a.fe_mean, k, a.fe_lo, a.fe_hi, "#333333", marker="o", ms=3, mfc="white"); yl.append(k); yt.append("Corroboration fixed effect (as published)"); k -= 1
    k -= 0.6
zero(ax); ax.set_yticks(yl); ax.set_yticklabels(yt, fontsize=7); ax.set_xlabel("Within-stratum H-score shift (control-cell SD, 95% CI;\ngrey bar, 95% prediction interval)")
ax.set_xlim(-5.6, 3.0)
save(fig, "FigS8", {"a": pd.DataFrame(rows), "b": LoD, "c_labs": L, "c_pooled": pd.DataFrame(prow)})
