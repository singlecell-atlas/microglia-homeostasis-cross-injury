#!/usr/bin/env python3
"""Figure 6. Transcript and protein measurements of microglial homeostatic genes (cross-cohort comparisons; different animals).
a  sorted-microglia proteome after tMCAO (PXD055588; 24 h; ipsilateral - contralateral, paired within 6 mice): per-protein
   estimate against nominal paired-t -log10 P (descriptive), homeostatic proteins labelled (stage4d/tp_gene_level.tsv.gz);
b  homeostatic proteins per mouse (ipsilateral - contralateral hemisphere, IL - CL, dots; results/glia_viz/proteomics, recomputed from the deposited LFQ table as in
   proteomics/03_pxd055588.py) beside the ischemic transcript estimate for the same gene (diamond; random-effects mean of the
   5 ischemia sc/snRNA-seq laboratories, one using pools of ten mice; different animals; 95% CI); dashed line: median shift of
   microglia-enriched proteins in the same sort (purity shift, stage4d/tp_purity_exploratory.tsv); protein values are not purity-corrected (purity-corrected
   program estimate in Figure S6) and attenuation is not specific to the homeostatic program (c), so no selective
   post-transcriptional uncoupling is implied;
c  RNA-protein response gap (attenuation = sign(transcript) x (transcript - protein), mean across genes) by program, 24 h (stage4d/tp_programme_discordance.tsv,
   tp_purity_exploratory.tsv);
d  homeostatic protein program across sorted-microglia proteomes (mouse circle, rat triangle; 95% CI);
e  per-cell P2Y12 in rat microglia after CCI, ipsilateral, per animal (mean of two staining panels) minus the sham mean;
   black: canonical CCI - sham estimate with 95% CI (stage4d/flow_p2y12_per_sample.tsv, flow_p2y12_contrasts.tsv);
f  perilesional per-cell TMEM119 immunofluorescence after mouse CCI (published per-cell data; descriptive, cells not
   attributable to animals) and, on a separate axis (no distance coordinate), cortical western blot per animal
   (stage4d/histology_mercurio_tmem119.tsv)."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
from scipy import stats
start()
SCALE_Y = 170 / 222  # layout only: reserve room for the figure legend without shrinking text
FH = 222 * SCALE_Y; fig = plt.figure(figsize=(W2, FH * MM))
def pos(x, y, w, h): return [x / 170, y * SCALE_Y / FH, w / 170, h * SCALE_Y / FH]
HC = c("homeo_microglia"); ISC = c("Ischaemia")
TG = pd.read_csv(S4D / "tp_gene_level.tsv.gz", sep="\t"); TG = TG[(TG.protein == "PXD055588_tMCAO_24h") & (TG.transcript == "isc")].copy()
# ---- a volcano
TG["tval"] = TG.p / TG.p_se; TG["P"] = 2 * stats.t.sf(np.abs(TG.tval), TG.p_df); TG["mlog10P"] = -np.log10(TG.P)
ax = fig.add_axes(pos(13, 157, 58, 56)); label(ax, "a", dx=-0.19, dy=1.07)
o = TG[~TG.homeostatic]; h = TG[TG.homeostatic]
ax.scatter(o.p, o.mlog10P, s=2, color="#BDBDBD", lw=0, rasterized=True, label=f"Other proteins ({len(o):,})")
ax.scatter(h.p, h.mlog10P, s=12, color=HC, lw=0.4, edgecolors="white", zorder=3, label=f"Homeostatic ({len(h)})")
LBL = {"Olfml3": (4, 0), "Cx3cr1": (4, 0), "Selplg": (4, 2), "Gpr34": (4, -3), "Slc2a5": (4, -2), "P2ry12": (30, -2), "Tmem119": (22, -2)}
for r in h.itertuples():   # remaining homeostatic proteins are unlabelled here and shown individually in b
    if r.gene in LBL: ax.annotate(r.gene, (r.p, r.mlog10P), xytext=LBL[r.gene], textcoords="offset points", fontsize=7, style="italic",
                                  arrowprops=dict(arrowstyle="-", lw=0.4, color="#555555") if r.gene in ("P2ry12", "Tmem119") else None)
lim = np.ceil(np.nanpercentile(np.abs(TG.p), 99.8) * 2) / 2; ax.set_xlim(-lim, lim); zero(ax)
ax.set_xlabel("Protein, injured − contralateral hemisphere (log$_2$)"); ax.set_ylabel("−log$_{10}$ P (paired t, nominal)")
ax.legend(frameon=False, fontsize=7, loc="upper left"); ax.set_title("Sorted microglia, tMCAO 24 h (6 mice)", fontsize=7, pad=2)
# ---- b per-mouse homeostatic proteins vs transcript estimate
PA = pd.read_csv(VIZ / "proteomics/PXD055588_homeostatic_proteins_per_animal.tsv", sep="\t")
W = PA.pivot_table(index=["gene", "animal"], columns="side", values="log2_abund").reset_index(); W["d"] = W.IL - W.CL
chk = W.groupby("gene").d.mean().reindex(h.gene); assert np.allclose(chk.values, h.set_index("gene").p.values, atol=2e-3), (chk, h[["gene", "p"]])
genes = h.sort_values("t").gene.tolist()
ax = fig.add_axes(pos(90, 157, 78, 56)); label(ax, "b", dx=-0.12, dy=1.07)
Bd = []
for i, g in enumerate(genes):
    v = W[W.gene == g].d; ax.scatter(i - 0.12 + np.linspace(-0.05, 0.05, len(v)), v, s=6, color=HC, lw=0.3, edgecolors="white", zorder=3)
    ax.plot([i - 0.22, i - 0.02], [v.mean()] * 2, color="#1A1A1A", lw=0.8)
    r = h.set_index("gene").loc[g]; ci(ax, i + 0.15, r.t, r.t_lo, r.t_hi, ISC, marker="D", horizontal=False, ms=2.5)
    for a_, val in zip(W[W.gene == g].animal, v): Bd.append(dict(gene=g, animal=a_, protein_IL_minus_CL=val))
    Bd.append(dict(gene=g, animal="transcript_ischemia_DL", protein_IL_minus_CL=np.nan, transcript_est=r.t, transcript_lo=r.t_lo, transcript_hi=r.t_hi))
zero(ax, "y"); ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=90, fontsize=7, style="italic"); ax.set_xlim(-0.6, len(genes) - 0.4)
PS = pd.read_csv(S4D / "tp_purity_exploratory.tsv", sep="\t"); ps = PS[(PS.protein == "PXD055588_tMCAO_24h") & (PS.quantity == "purity_shift_Microglia_enriched_protein_median")].est.iloc[0]
ax.axhline(ps, color=HC, lw=0.6, ls="--", label=f"Purity shift: microglia-enriched proteins,\nsame sort (+{ps:.2f})")
ax.set_ylabel("Change (log$_2$)")
ax.scatter([], [], s=6, color=HC, label="Protein: injured − contralateral hemisphere,\nper mouse (this proteome)"); ax.plot([], [], "D", color=ISC, ms=2.5, label="RNA: injured − control animals, ischemia\nsc/snRNA-seq (other laboratories)")
ax.set_ylim(-5.4, 1.45); ax.legend(frameon=False, fontsize=7, loc="lower right", ncol=1, borderaxespad=0.2)
# ---- c attenuation
PD = pd.read_csv(S4D / "tp_programme_discordance.tsv", sep="\t"); PD = PD[(PD.protein == "PXD055588_tMCAO_24h") & (PD.transcript == "isc")]
PU = pd.read_csv(S4D / "tp_purity_exploratory.tsv", sep="\t"); PU = PU[PU.protein == "PXD055588_tMCAO_24h"]
sel = ["homeo_microglia", "dam_lipid", "ifn_type1", "lipid_handling", "proliferation", "oxphos_nuclear", "ribosomal_proteins"]
A = PD.set_index("programme").loc[sel][["A", "A_lo", "A_hi", "n"]].reset_index()
mg = PU[PU.quantity == "MGenriched_txdown_attenuation_mean"].iloc[0]
A = pd.concat([A.iloc[:1], pd.DataFrame([dict(programme="mg_enriched_down", A=mg.est, A_lo=mg.lo, A_hi=mg.hi, n=mg.n)]), A.iloc[1:]], ignore_index=True)
lab = dict(PL, mg_enriched_down="Microglia-enriched,\ntranscript down")
ax = fig.add_axes(pos(34, 84, 37, 50)); label(ax, "c", dx=-0.85, dy=1.08)
y = np.arange(len(A))[::-1]
for yi, r in zip(y, A.itertuples()):
    col = HC if r.programme == "homeo_microglia" else c("translatome") if r.programme == "mg_enriched_down" else "#9A9A9A"
    ci(ax, r.A, yi, r.A_lo, r.A_hi, col)
zero(ax); ax.set_yticks(y); ax.set_yticklabels([f"{lab[p]} ({int(n)})" for p, n in zip(A.programme, A.n)], fontsize=7)
ax.xaxis.set_major_locator(plt.MultipleLocator(0.5)); ax.set_xlabel("RNA–protein response gap (log$_2$)"); ax.set_title("tMCAO 24 h", fontsize=7, pad=2)
# ---- d sorted proteomes
P55 = pd.read_csv(S4 / "proteomics/PXD055588_microglia_IL_vs_CL.tsv", sep="\t").set_index("programme").loc["homeo_microglia"]
rows = [("tMCAO 24 h, hemispheres (6 pairs)", P55.est, P55.lo, P55.hi, "Ischaemia", "mouse")]
pe = pd.read_csv(S4 / "proteomics/programme_effects.tsv", sep="\t")
for tp, n in [("3 d", "12 v 12"), ("7 d", "8 v 12")]:   # 28 d: < 4 homeostatic proteins quantified in every sample (not scorable)
    r = pe[(pe.contrast == f"mFPI {tp} vs naive, sorted microglia") & (pe.programme == "homeo_microglia")].iloc[0]; rows.append((f"Diffuse FPI {tp} ({n})", r.est, r.lo, r.hi, "TBI", "mouse"))
p67 = pd.read_csv(S4D / "PXD067584_programme_effects.tsv", sep="\t")
for age in ["3", "15", "20"]:
    r = p67[(p67.programme == "homeo_microglia") & (p67.analysis == f"PXD067584_microglia_{age}mo_TBIveh_vs_sham")].iloc[0]; rows.append((f"CCI 30 d, {age} months (5 v 5)", r.est, r.lo, r.hi, "TBI", "mouse"))
hi_ = pd.read_csv(S4D / "PXD045168_programme_effects.tsv", sep="\t").set_index("programme").loc["homeo_microglia"]
rows.append(("Neonatal HI 72 h, rat (5 v 5)", hi_.est, hi_.lo, hi_.hi, "Ischaemia", "rat"))
ax = fig.add_axes(pos(128, 84, 40, 50)); label(ax, "d", dx=-0.97, dy=1.08)
y = np.arange(len(rows))[::-1]; Cd = []
for yi, (nm, e, lo, hi, cat, spc) in zip(y, rows): ci(ax, e, yi, lo, hi, c(cat), marker="o" if spc == "mouse" else "^"); Cd.append(dict(row=nm, est=e, lo=lo, hi=hi, category=cat, species=spc))
ax.axvspan(-0.5, 0.5, color="#F0F0F0", zorder=0, lw=0); zero(ax); ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=7)
ax.set_xlabel("Homeostatic protein program,\ninjured − control (log$_2$, 95% CI)"); ax.set_title("Sorted microglia proteomes", fontsize=7, pad=2); ax.set_xlim(-0.8, 0.8); ax.set_xticks([-0.5, 0, 0.5])   # only ticks inside the limits (same as displayed before)
# ---- e rat flow per animal
FS = pd.read_csv(S4D / "flow_p2y12_per_sample.tsv", sep="\t"); FS = FS[FS.side == "ipsi"].groupby(["tp", "group", "animal"]).p2y12_med.mean().reset_index()
F = pd.read_csv(S4D / "flow_p2y12_contrasts.tsv", sep="\t"); F = F[(F.contrast == "CCI_ipsi_minus_sham_ipsi") & (F.quantity == "p2y12_med")].set_index("tp")
order = ["3h", "1d", "2d", "7d", "14d", "21d", "28d"]
ax = fig.add_axes(pos(17, 12, 64, 44)); label(ax, "e", dx=-0.21, dy=1.16); Ed = []
for i, tp in enumerate(order):
    g = FS[FS.tp == tp]; sm = g[g.group == "sham"].p2y12_med.mean()
    assert abs((g[g.group == "CCI"].p2y12_med.mean() - sm) - F.loc[tp, "est"]) < 1e-3, tp
    for grp, off, fc in [("sham", -0.15, "white"), ("CCI", 0.0, c("flow"))]:
        v = g[g.group == grp].p2y12_med - sm
        ax.scatter(i + off + np.linspace(-0.04, 0.04, len(v)), v, marker="^", s=12, facecolors=fc, edgecolors=c("flow"), lw=0.6, zorder=3)
        for a_, val in zip(g[g.group == grp].animal, v): Ed.append(dict(tp=tp, group=grp, animal=a_, p2y12_minus_sham_mean=val))
    r = F.loc[tp]; ci(ax, i + 0.17, r.est, r.lo, r.hi, "#1A1A1A", horizontal=False, ms=2.5)
ax.axhspan(-0.25, 0.25, color="#F0F0F0", zorder=0, lw=0); zero(ax, "y"); ax.set_xticks(range(len(order))); ax.set_xticklabels([o.replace("h", " h").replace("d", " d") for o in order], fontsize=7)
ax.set_ylabel("Per-cell P2Y12 minus sham mean\n(median, asinh units)"); ax.set_xlabel("Time after CCI"); ax.set_title("Rat CCI, flow cytometry (ipsilateral)", fontsize=7, pad=12)
figstyle.symmetric(ax, y=True)
ax.scatter([], [], marker="^", s=12, facecolors="white", edgecolors=c("flow"), label="Sham"); ax.scatter([], [], marker="^", s=12, color=c("flow"), label="CCI")
ax.plot([], [], "o", color="#1A1A1A", ms=2.5, label="CCI − sham, 95% CI"); ax.legend(frameon=False, fontsize=7, loc="lower center", bbox_to_anchor=(0.5, 0.98), ncol=3, borderaxespad=0, handletextpad=0.3, columnspacing=1.2)
# ---- f histology
H = pd.read_csv(S4D / "histology_mercurio_tmem119.tsv", sep="\t")
ax = fig.add_axes(pos(105, 12, 44, 44)); label(ax, "f", dx=-0.27, dy=1.16)
dist = {"contusion edge": 0, "intermediate (~350 um)": 350, "distance (~700 um)": 700}
for tp, col in [("4d", c("early")), ("7d", c("late"))]:
    hh = H[H.source.str.contains("per-cell") & (H.time == tp) & H.region.isin(dist)]
    ax.plot([dist[r] for r in hh.region], hh.est_log2_TBI_vs_sham, "o-", color=col, ms=3, lw=0.8, label=f"Immunofluorescence per cell, {tp.replace('d', ' d')}")
zero(ax, "y"); ax.set_xticks([0, 350, 700]); ax.set_xticklabels(["Edge", "350", "700"], fontsize=7); ax.set_xlim(-90, 790); ax.set_xlabel("Distance from contusion edge (µm)")
ax.set_ylabel("TMEM119, CCI vs sham (log$_2$)"); ax.set_ylim(-2.5, 0.5); ax.legend(frameon=False, fontsize=7, loc="upper left", borderaxespad=0.1, labelspacing=0.2, handlelength=1.5); ax.set_title("Mouse CCI, perilesional (published data)", fontsize=7, pad=2)
axw = fig.add_axes(pos(156, 12, 10, 44), sharey=ax)   # western blot: no distance coordinate, so a separate axis
wb = H[H.source.str.contains("western") & (H.region == "cortex")].iloc[0]
axw.errorbar([0], [wb.est_log2_TBI_vs_sham], yerr=[[wb.est_log2_TBI_vs_sham - wb.lo], [wb.hi - wb.est_log2_TBI_vs_sham]], fmt="s", color=c("histology"), ms=3, elinewidth=0.6, capsize=0)
zero(axw, "y"); axw.set_xlim(-0.6, 0.6); axw.set_xticks([0]); axw.set_xticklabels(["Western\nblot, 4 d"], fontsize=7); axw.tick_params(labelleft=False)
axw.set_title("Cortex\n(4 v 4)", fontsize=7, pad=2)
save(fig, "Fig6", {"a": TG[["gene", "p", "p_se", "p_df", "tval", "P", "homeostatic"]], "b": pd.DataFrame(Bd), "c": A, "d": pd.DataFrame(Cd), "e": pd.DataFrame(Ed),
                   "e_contrasts": F.loc[order].reset_index(), "f": H})
print("QA ok: per-mouse proteins and per-animal flow reproduce canonical estimates")
