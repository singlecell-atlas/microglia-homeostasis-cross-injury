#!/usr/bin/env python3
"""Supplementary Figure 3. Astrocyte reactive and homeostatic programmes across layers (mouse).
Sources: cellstate/cellstate_lab_effects.tsv (astrocyte within-stratum H shift); perturbation/GSE276182_contrasts.tsv (astrocyte
IKK2 gain of function, CHI 3 d, sorted astrocytes); stage4c/il1_plx_contrasts.tsv (GSE228309 PLX3397, CCI 5 d, bulk cortex);
stage4d/bulk_rna_programmes.tsv (GSE225110 astrocyte RiboTag); proteomics/programme_effects.tsv (bulk tissue) and
stage4d/PXD067584_programme_effects.tsv (isolated astrocytes, CCI 30 d).
a  astrocyte within-stratum homeostatic shift per laboratory;  b  IKK2 gain of function (sham) and injury (control genotype);
c  PLX3397 - vehicle after CCI (positive control: microglial programmes);  d  astrocyte RiboTag, stroke - sham;
e  astrocyte homeostatic and pan-reactive protein programmes (bulk tissue: composition-weighted)."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start()
FH = 150
fig = plt.figure(figsize=(W2, FH * MM))
def A(l, b, w, h): return fig.add_axes([l / 170, b / FH, w / 170, h / FH])   # positions in mm
cat = {"Jha_Pitt": "TBI", "Dietrich_Miami": "TBI", "Yang_UCLA": "TBI", "Ji_Petretto": "TBI", "Hao": "Ischaemia", "Lv": "Ischaemia", "ZhangW": "Ischaemia", "LiP": "Ischaemia", "Dong": "Ischaemia", "Ninkovic": "StabWound"}
L = pd.read_csv(S4 / "cellstate/cellstate_lab_effects.tsv", sep="\t"); L = L[(L.celltype == "Astrocyte") & (L.variant == "primary") & (L.quantity == "within")].set_index("lab").reindex(list(cat)).dropna(subset=["est"]).reset_index()
ax = A(23, 88, 24, 48); label(ax, "a", dx=-0.85, dy=1.10)
forest(ax, [LABN[l] for l in L.lab], L.est.values, L.lo.values, L.hi.values, [c(cat[l]) for l in L.lab]); ax.set_xlabel("Astrocyte within-stratum\nH-score shift (control-cell SD)"); figstyle.symmetric(ax, x=True)
K = pd.read_csv(S4 / "perturbation/GSE276182_contrasts.tsv", sep="\t"); K = K[(K.celltype == "Astrocyte") & (K.mutant == "IKK2_GoF")]
pg = ["nfkb_cytokine", "reactive_astro_pan", "ifn_type1", "mhc2_antigen", "dam_lipid", "homeo_astrocyte"]
ax = A(80, 88, 28, 48); label(ax, "b", dx=-1.10, dy=1.10)
Bd = []
for cn, col, off in [("mutant_minus_control_in_sham", c("flow"), 0.15), ("injury_effect_Control", c("neutral"), -0.15)]:
    for i, p in enumerate(pg):
        r = K[(K.contrast == cn) & (K.programme == p)].iloc[0]; ci(ax, r.est, len(pg) - 1 - i + off, r.lo, r.hi, col); Bd.append(dict(contrast=cn, programme=p, est=r.est, lo=r.lo, hi=r.hi))
zero(ax); ax.set_yticks(range(len(pg))[::-1]); ax.set_yticklabels([PL[p] for p in pg], fontsize=7); ax.set_xlabel("Sorted astrocytes (log$_2$ score)")
ax.plot([], [], "o", color=c("flow"), label="IKK2 GoF − control (sham)"); ax.plot([], [], "o", color=c("neutral"), label="CHI − sham (control)")
ax.legend(frameon=False, fontsize=7, loc="lower left", bbox_to_anchor=(-0.45, 1.01), borderaxespad=0, handletextpad=0.2, labelspacing=0.2)
X = pd.read_csv(S4 / "stage4c/il1_plx_contrasts.tsv", sep="\t"); X = X[X.dataset == "GSE228309"]
pp = ["homeo_microglia", "dam_lipid", "mhc2_antigen", "complement", "reactive_astro_pan", "homeo_astrocyte"]
ax = A(140, 88, 27, 48); label(ax, "c", dx=-0.85, dy=1.10)
Cd = []
for cn, col, off in [("PLX_minus_vehicle", c("translatome"), 0.15), ("injury_vehicle_minus_sham", c("neutral"), -0.15)]:
    for i, p in enumerate(pp):
        r = X[(X.contrast == cn) & (X.programme == p)].iloc[0]; ci(ax, r.est, len(pp) - 1 - i + off, r.lo, r.hi, col); Cd.append(dict(contrast=cn, programme=p, est=r.est, lo=r.lo, hi=r.hi))
zero(ax); ax.set_yticks(range(len(pp))[::-1]); ax.set_yticklabels([PL[p] for p in pp], fontsize=7); ax.set_xlabel("Bulk cortex, CCI 5 d\n(log$_2$ score)")
ax.plot([], [], "o", color=c("translatome"), label="PLX3397 − vehicle (5 v 5)"); ax.plot([], [], "o", color=c("neutral"), label="CCI − sham (5 v 4)")
ax.legend(frameon=False, fontsize=7, loc="lower right", bbox_to_anchor=(1.05, 1.01), borderaxespad=0, handletextpad=0.2, labelspacing=0.2)
B = pd.read_csv(S4D / "bulk_rna_programmes.tsv", sep="\t"); pr = ["reactive_astro_pan", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "homeo_astrocyte"]
ax = A(31, 16, 27, 48); label(ax, "d", dx=-1.05, dy=1.10)
Dd = []
for ds, col, off in [("GSE225110_Astrocyte_IP_4hours", c("early"), 0.15), ("GSE225110_Astrocyte_IP_3days", c("late"), -0.15)]:
    for i, p in enumerate(pr):
        r = B[(B.dataset == ds) & (B.programme == p)].iloc[0]; ci(ax, r.est, len(pr) - 1 - i + off, r.lo, r.hi, col); Dd.append(dict(dataset=ds, programme=p, est=r.est, lo=r.lo, hi=r.hi, n_inj=r.n_inj, n_ctl=r.n_ctl))
zero(ax); ax.set_yticks(range(len(pr))[::-1]); ax.set_yticklabels([PL[p] for p in pr], fontsize=7); ax.set_xlabel("Astrocyte RiboTag,\nstroke − sham (log$_2$)")
ax.plot([], [], "o", color=c("early"), label="4 h (20 v 12)"); ax.plot([], [], "o", color=c("late"), label="3 d (16 v 16)"); ax.legend(frameon=False, fontsize=7, loc="lower right", handletextpad=0.2, borderaxespad=0.2)
PE = pd.read_csv(S4 / "proteomics/programme_effects.tsv", sep="\t"); P67 = pd.read_csv(S4D / "PXD067584_programme_effects.tsv", sep="\t")
rows = [("CHI cortex 48 h (bulk)", "CHI 1-hit 48 h vs sham, ipsilateral cortex"), ("CCI hippocampus 1 d (bulk)", "CCI 1 d vs sham, hippocampus"), ("CCI hippocampus 7 d (bulk)", "CCI 7 d vs sham, hippocampus (secondary)"),
        ("MCAO brain 24 h (bulk)", "MCAO 24 h vs sham, brain")]
E = []
for nm, cn in rows:
    for p in ["homeo_astrocyte", "reactive_astro_pan"]:
        r = PE[(PE.contrast == cn) & (PE.programme == p)]
        E.append(dict(row=nm, programme=p, est=r.est.iloc[0] if len(r) else np.nan, lo=r.lo.iloc[0] if len(r) else np.nan, hi=r.hi.iloc[0] if len(r) else np.nan))
for age in ["3", "15", "20"]:
    for p in ["homeo_astrocyte", "reactive_astro_pan"]:
        r = P67[(P67.analysis == f"PXD067584_astrocyte_{age}mo_TBIveh_vs_sham") & (P67.programme == p)].iloc[0]; E.append(dict(row=f"CCI 30 d astrocytes, {age} mo", programme=p, est=r.est, lo=r.lo, hi=r.hi))
E = pd.DataFrame(E); names = list(dict.fromkeys(E.row))
ax = A(94, 16, 52, 48); label(ax, "e", dx=-0.55, dy=1.10)
for i, nm in enumerate(names):
    for p, off in [("homeo_astrocyte", 0.15), ("reactive_astro_pan", -0.15)]:
        r = E[(E.row == nm) & (E.programme == p)].iloc[0]
        if np.isfinite(r.est): ci(ax, r.est, len(names) - 1 - i + off, r.lo, r.hi, c(p))
ax.axvspan(-0.5, 0.5, color="#F0F0F0", zorder=0, lw=0); zero(ax); ax.set_yticks(range(len(names))[::-1]); ax.set_yticklabels([n.replace(" (bulk)", "").replace(" astrocytes", "") for n in names], fontsize=7); ax.set_xlabel("Protein program, injured − control (log$_2$)")
ax.axhline(len(names) - 4.5, color="#BBBBBB", lw=0.5)   # bulk tissue (top four rows) vs isolated astrocytes (bottom three)
ax.text(1.02, len(names) - 2.5, "Bulk tissue\n(not cell-\nspecific)", transform=ax.get_yaxis_transform(), fontsize=7, va="center", ha="left", style="italic")
ax.text(1.02, 1.0, "Isolated\nastrocytes", transform=ax.get_yaxis_transform(), fontsize=7, va="center", ha="left", style="italic")
ax.plot([], [], "o", color=c("homeo_astrocyte"), label=PL["homeo_astrocyte"]); ax.plot([], [], "o", color=c("reactive_astro_pan"), label=PL["reactive_astro_pan"]); ax.legend(frameon=False, fontsize=7, loc="lower left", bbox_to_anchor=(-0.05, 1.01), ncol=2, borderaxespad=0, handletextpad=0.2, columnspacing=0.8)
save(fig, "FigS3", {"a": L[["lab", "est", "lo", "hi", "n_inj", "n_ctl"]], "b": pd.DataFrame(Bd), "c": pd.DataFrame(Cd), "d": pd.DataFrame(Dd), "e": E})
