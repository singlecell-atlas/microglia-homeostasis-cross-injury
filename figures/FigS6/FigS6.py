#!/usr/bin/env python3
"""Supplementary Figure 6. Transcript-protein comparisons in detail (mouse; cross-cohort, not paired measurements).
Sources: stage4d/tp_gene_level.tsv.gz, tp_homeostatic_readings.tsv, tp_determinants.tsv, reference/fornasiero2018_cortex_halflife.tsv.
a  per-gene protein effect (PXD055588, tMCAO 24 h, IL - CL) against the ischaemic transcript estimate (DL mean of 5
   laboratories); homeostatic genes highlighted; OLS line;
b  homeostatic attenuation with 95% CI for every protein dataset x transcript reference, with the 97.5th percentile of the
   matched null (abundance x sign) and the prespecified reading;
c  attenuation against healthy-cortex protein half-life (Fornasiero et al. 2018), PXD055588;
d  Spearman correlations of attenuation with covariates (bootstrap 95% CI).
e  shifts of cell-type-enriched protein classes in the same sort (purity) and the homeostatic program before and after the
   exploratory purity correction (stage4d/tp_purity_exploratory.tsv; moved from the master Figure 6b)."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
from scipy.stats import spearmanr
start()
G = pd.read_csv(S4D / "tp_gene_level.tsv.gz", sep="\t"); g = G[(G.protein == "PXD055588_tMCAO_24h") & (G.transcript == "isc")]
FH = 215; fig = plt.figure(figsize=(W2, FH * MM))
def AX(x, y, w, h): return fig.add_axes([x / 170, y / FH, w / 170, h / FH])   # layout in mm from bottom-left
def LB(ax, l, xm, ym):   # panel letter at (xm, ym) mm, via figstyle.panel_label
    b = ax.get_position(); return label(ax, l, dx=(xm / 170 - b.x0) / b.width, dy=(ym / FH - b.y0) / b.height)
ax = AX(18, 160, 44, 47); LB(ax, "a", 4, 207)
ax.scatter(g.t, g.p, s=2, color="#BBBBBB", lw=0, rasterized=True)
h = g[g.homeostatic]; ax.scatter(h.t, h.p, s=10, color=c("homeo_microglia"), zorder=3)
OFF = {"P2ry12": (-6, 16), "Cx3cr1": (4, 8), "Tmem119": (10, -22), "Slc2a5": (-4, -40)}
for r in h[h.gene.isin(list(OFF))].itertuples(): ax.annotate(r.gene, (r.t, r.p), xytext=OFF[r.gene], textcoords="offset points", fontsize=7, style="italic", arrowprops=dict(arrowstyle="-", lw=0.4, color="#555555"))
b = np.polyfit(g.t, g.p, 1); xx = np.array([-3, 5]); ax.plot(xx, np.polyval(b, xx), color=c("translatome"), lw=0.7)
zero(ax); zero(ax, "y"); ax.set_xlim(-3, 5); ax.set_ylim(-3, 3)
ax.set_xlabel("RNA, ischemia (log$_2$FC)"); ax.set_ylabel("Protein, injured −\ncontralateral hemisphere (log$_2$)"); ax.text(4.9, -2.85, f"slope {b[0]:.2f}; {len(g):,} genes", ha="right", fontsize=7)
R = pd.read_csv(S4D / "tp_homeostatic_readings.tsv", sep="\t")
ax = AX(100, 122, 40, 85); LB(ax, "b", 70, 207)
TRN = {"isc": "ischemia RNA", "isc_sc": "ischemia RNA, scRNA-seq only", "tbi": "TBI RNA", "tbi_sc": "TBI RNA, scRNA-seq only"}
PRN = {"PXD055588_tMCAO_24h": "tMCAO 24 h", "PXD033628_mFPI_3d": "FPI 3 d", "PXD033628_mFPI_7d": "FPI 7 d", "PXD033628_mFPI_28d": "FPI 28 d"}
lab = [f"{PRN[r.protein]} v {TRN[r.transcript]}".replace(", scRNA-seq only", ",\nscRNA-seq only") for r in R.itertuples()]
y = forest(ax, lab, R.homeo_A.values, R.homeo_A_lo.values, R.homeo_A_hi.values, [c("Ischaemia") if "tMCAO" in p else c("TBI") for p in R.protein], fs=7)
ax.scatter(R.null1_A_q975, y, marker="|", s=40, color="#555555", zorder=4, label="Matched null, 97.5th percentile")
RDN = {"R-TP-a": "homeostatic-specific", "R-TP-b": "generic attenuation", "R-TP-c": "no dissociation"}
for yi, r in zip(y, R.itertuples()): ax.text(2.2, yi, RDN[r.reading.split(" ")[0]], fontsize=7, va="center")
ax.text(2.2, y.max() + 0.9, "Prespecified reading", fontsize=7, va="bottom", style="italic")
ax.set_xlabel("Homeostatic RNA–protein\nresponse gap (log$_2$)"); ax.set_xlim(-0.5, 2.1); ax.legend(frameon=False, fontsize=7, loc="lower left", bbox_to_anchor=(-0.1, 1.0), borderaxespad=0, handletextpad=0.2)
HL = pd.read_csv(S4D / "reference/fornasiero2018_cortex_halflife.tsv", sep="\t", index_col=0).iloc[:, 0]
gg = g.assign(hl=HL.reindex(g.gene).values).dropna(subset=["hl"])
ax = AX(18, 108, 44, 34); LB(ax, "c", 4, 143)
ax.scatter(gg.hl, gg.A, s=3, color="#888888", lw=0, rasterized=True); ax.set_xscale("log"); ax.set_xticks([1, 10, 100])
ax.set_xlabel("Protein half-life, healthy cortex (days)"); ax.set_ylabel("RNA–protein response\ngap (log$_2$)"); zero(ax, "y")
ax.text(0.98, 0.95, f"ρ = {spearmanr(gg.hl, gg.A)[0]:.2f}; n = {len(gg)}", transform=ax.transAxes, ha="right", fontsize=7, va="top")
Dt = pd.read_csv(S4D / "tp_determinants.tsv", sep="\t"); Dt = Dt[(Dt.outcome == "A") & ~Dt.covariate.str.startswith("homeostatic")]
ax = AX(50, 16, 30, 72); LB(ax, "d", 4, 90)
COV = {"p_abund": "protein abundance", "log_tabund": "RNA abundance", "detect": "protein detection rate", "log_halflife": "protein half-life"}
PRN2 = {"PXD055588": "tMCAO", "PXD033628": "FPI"}
lab = [f"{PRN2[r.protein.split('_')[0]]} {r.protein.split('_')[-1].replace('h', ' h').replace('d', ' d')} · {COV[r.covariate]}" for r in Dt.itertuples()]
forest(ax, lab, Dt.spearman.values, Dt.lo.values, Dt.hi.values, [c("Ischaemia") if "PXD055588" in p else c("TBI") for p in Dt.protein], fs=7)
ax.set_xlabel("Spearman ρ with the\nRNA–protein response gap"); figstyle.symmetric(ax, x=True)

# ---- e protein classes in the same sort (purity) and the homeostatic program before/after purity correction (moved from Figure 6b)
PU = pd.read_csv(S4D / "tp_purity_exploratory.tsv", sep="\t"); PU = PU[PU.protein == "PXD055588_tMCAO_24h"]
q = [("purity_shift_Microglia_enriched_protein_median", "Microglia-enriched"), ("purity_shift_Astrocyte_enriched_protein_median", "Astrocyte-enriched"),
     ("purity_shift_Oligodendrocyte_enriched_protein_median", "Oligodendrocyte-enriched"), ("purity_shift_Endothelial_enriched_protein_median", "Endothelial-enriched"),
     ("purity_shift_Pericyte_enriched_protein_median", "Pericyte-enriched")]
P55 = pd.read_csv(S4 / "proteomics/PXD055588_microglia_IL_vs_CL.tsv", sep="\t").set_index("programme").loc["homeo_microglia"]
rows = [(nm, PU[PU.quantity == k].iloc[0]) for k, nm in q]; rows = [(nm, r.est, r.lo, r.hi, int(r.n), "#7A7F85") for nm, r in rows]
pc = PU[PU.quantity == "homeostatic_protein_mean_purity_corrected"].iloc[0]
rows += [("Homeostatic program", P55.est, P55.lo, P55.hi, int(P55.n_proteins), c("homeo_microglia")), ("Homeostatic, purity-corrected", pc.est, pc.lo, pc.hi, int(pc.n), c("homeo_microglia"))]
ax = AX(131, 22, 36, 60); LB(ax, "e", 86, 90)
y = np.arange(len(rows))[::-1]; Ed = []
for yi, (nm, e_, lo, hi, n, col) in zip(y, rows): ci(ax, e_, yi, lo, hi, col, mfc="white" if "corrected" in nm else col); Ed.append(dict(row=nm, est=e_, lo=lo, hi=hi, n=n))
zero(ax); ax.axhline(1.5, color="#E0E0E0", lw=0.5); ax.set_yticks(y); ax.set_yticklabels([f"{r[0]} ({r[4]})" for r in rows], fontsize=7)
ax.set_xlabel("Protein, injured − contralateral\nhemisphere (log$_2$, 95% CI)"); ax.set_title("tMCAO 24 h sort: purity and\ncorrection (exploratory)", fontsize=7, pad=2); figstyle.symmetric(ax, x=True); ax.set_xticks([-0.5, 0, 0.5])
save(fig, "FigS6", {"e": pd.DataFrame(Ed), "a": g[["gene", "t", "t_se", "p", "p_se", "A", "homeostatic"]], "b": R, "c": gg[["gene", "hl", "A"]], "d": Dt})
