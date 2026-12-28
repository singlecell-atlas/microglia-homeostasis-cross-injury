#!/usr/bin/env python3
"""Supplementary Figure 10. What the homeostatic score measures, and assay dependence (post-review, D90 plan families C and D2).
Sources: results/discovery_s6/s6_C_category_summaries.tsv (alternative scores C1-C5 and per-gene within-stratum shifts C6,
primary R strata; per-gene animal-level log2 CPM and log2 UMI per cell C7, Dev-1), s6_D2_assay_boundary.tsv.
a  within-stratum shift for the primary and alternative homeostatic scores (relative scores vs absolute captured UMI);
b  within-stratum shift of ten principal homeostatic genes (per-cell log1p CP10k standardized to control cells);
c  animal-level total change per gene: relative (log2 CPM, filled) and captured UMI per cell (open), microglia;
d  laboratory within-stratum estimate against detection of P2ry12 in control microglia; triangles, single-nucleus datasets."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start(); R6 = RES / "discovery_s6"
C = pd.read_csv(R6 / "s6_C_category_summaries.tsv", sep="\t"); C = C[C.cat.isin(["TBI", "Ischaemia"])]
G10 = ["P2ry12", "Tmem119", "Cx3cr1", "Sall1", "Gpr34", "Siglech", "Csf1r", "Hexb", "P2ry13", "Fcrls"]
fig = plt.figure(figsize=(W2, 165 * MM))
SC = [("H_primary", "Primary score"), ("H_nobg", "No background"), ("H_detbg", "Detection-matched background"), ("H_genez", "Mean of per-gene z-scores"),
      ("H_frac", "Homeostatic UMI fraction"), ("H_absumi", "Captured homeostatic UMI per cell")]
def two(ax, keys, fam, q):
    y = np.arange(len(keys))[::-1]; rows = []
    for yi, (k, lab) in zip(y, keys):
        for cat, off in [("TBI", 0.15), ("Ischaemia", -0.15)]:
            r = C[(C.family == fam) & (C.spec == k) & (C.quantity == q) & (C.cat == cat)]
            if r.empty: continue
            r = r.iloc[0]; ci(ax, r["mean"], yi + off, r.lo, r.hi, c(cat), ms=2.5); rows.append(dict(spec=k, label=lab, cat=cat, k=r.k, mean=r["mean"], lo=r.lo, hi=r.hi, n_neg=r.n_neg))
    zero(ax); ax.set_yticks(y); ax.set_yticklabels([k[1] for k in keys], fontsize=7); return pd.DataFrame(rows)
ax = fig.add_axes([0.29, 0.62, 0.22, 0.33]); label(ax, "a", dx=-1.27); A = two(ax, SC, "C_alt_score", "within"); ax.set_xlabel("Within-stratum shift (control-cell SD)")
ax.plot([], [], "o", color=c("TBI"), label="TBI (4 labs)"); ax.plot([], [], "o", color=c("Ischaemia"), label="Ischemia (5 labs)"); ax.legend(frameon=False, fontsize=7, loc="lower left", bbox_to_anchor=(-0.6, 1.0), ncol=2, handletextpad=0.2)
ax = fig.add_axes([0.66, 0.62, 0.30, 0.33]); label(ax, "b", dx=-0.30); B = two(ax, [(f"g_{g}", g) for g in G10], "C6_per_gene", "within"); ax.set_xlabel("Within-stratum shift\n(control-cell SD)")
for t in ax.get_yticklabels(): t.set_fontstyle("italic")
ax = fig.add_axes([0.17, 0.08, 0.30, 0.39]); label(ax, "c", dx=-0.53)
keys = G10 + ["homeostatic_program_sum"]; y = np.arange(len(keys))[::-1]; rows = []
for yi, g in zip(y, keys):
    for cat, off in [("TBI", 0.22), ("Ischaemia", -0.22)]:
        for q, o2, mfc in [("log2cpm", 0.07, None), ("log2umi_per_cell", -0.07, "white")]:
            r = C[(C.family == "C7_per_gene_animal_level") & (C.spec == g) & (C.quantity == q) & (C.cat == cat)].iloc[0]
            ci(ax, r["mean"], yi + off + o2, r.lo, r.hi, c(cat), ms=2.2, mfc=mfc); rows.append(dict(gene=g, cat=cat, quantity=q, k=r.k, mean=r["mean"], lo=r.lo, hi=r.hi, n_neg=r.n_neg))
zero(ax); ax.set_yticks(y); ax.set_yticklabels(G10 + ["Program (sum)"], fontsize=7); ax.set_xlabel("Injured − control, microglia (log$_2$)")
for t in ax.get_yticklabels()[:-1]: t.set_fontstyle("italic")
ax.plot([], [], "o", color="#555555", ms=2.5, label="CPM (relative)"); ax.plot([], [], "o", color="#555555", mfc="white", ms=2.5, label="UMI per cell"); ax.legend(frameon=False, fontsize=7, loc="lower left", bbox_to_anchor=(-0.05, 1.0), ncol=2, handletextpad=0.2)
D = pd.read_csv(R6 / "s6_D2_assay_boundary.tsv", sep="\t")
# label positions only (data coordinates of the text; leader lines point to the unchanged data points)
LEAD = {"Newell_Iowa": (0.80, -1.1), "ZhangW": (0.80, -1.45), "Ninkovic": (0.80, -1.8), "Jha_Pitt": (0.80, -2.15), "LiP": (0.80, -2.5), "Hsieh_UCSF": (0.90, 0.55)}
ax = fig.add_axes([0.62, 0.08, 0.30, 0.39]); label(ax, "d", dx=-0.23)
for r in D.itertuples():
    col = c(r.category if r.category != "TBI_val" else "HeldOut"); mk = "^" if r.nuclear else "o"
    ci(ax, r.det_ctrl_P2ry12, r.within_est, r.det_ctrl_P2ry12, r.det_ctrl_P2ry12, col, marker=mk, ms=3.5); ax.plot([r.det_ctrl_P2ry12] * 2, [r.within_lo, r.within_hi], color=col, lw=0.6)
    txt = LABN[r.lab].replace(" (sn)", "").replace(" (stab)", ""); xy = (r.det_ctrl_P2ry12, r.within_est)
    if r.lab in LEAD: ax.annotate(txt, xy, xytext=LEAD[r.lab], textcoords="data", fontsize=7, va="center", ha="right" if LEAD[r.lab][0] < 0.85 else "center",
                                  arrowprops=dict(arrowstyle="-", lw=0.4, color="#888888", shrinkA=1, shrinkB=3))
    else: ax.annotate(txt, xy, xytext=(-4, 0) if r.lab == "Yang_UCLA" else (4, 0), textcoords="offset points", fontsize=7, va="center", ha="right" if r.lab == "Yang_UCLA" else "left")
zero(ax, "y"); ax.set_xlabel("Control microglia with ≥ 1 P2ry12 UMI (fraction)"); ax.set_ylabel("Within-stratum shift (control-cell SD)"); ax.set_xlim(0.35, 1.05)
save(fig, "FigS10", {"a": A, "b": B, "c": pd.DataFrame(rows), "d": D})
