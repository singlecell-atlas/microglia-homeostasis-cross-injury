#!/usr/bin/env python3
"""Supplementary Figure 4. Perturbations whose prespecified positive controls failed (inconclusive), and microglial
repopulation (mouse). Sources: perturbation/GSE328709_contrasts.tsv (microglial Ifnar1 KO, TBI 7 d, sorted microglia scRNA);
perturbation/GSE276182_contrasts.tsv (astrocyte IKK2 loss of function, CHI 3 d); stage4c/il1_plx_contrasts.tsv (GSE228309
anakinra, CCI 5 d; GSE196121 repopulated vs vehicle microglia, CCI 30 d).
Panels a-c: prespecified programme-level positive-control readings not met (inconclusive); d: separate late-time comparison (D88).
a  IFNAR: injury effects in WT and KO microglia (positive control: type I IFN reduced in KO; failed);
b  IKK2 LoF: NF-kB programme (positive control; failed);  c  anakinra: NF-kB programme (positive control; failed);
d  repopulated - vehicle after CCI, 30 d (10 v 10)."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start()
fig = plt.figure(figsize=(W2, 135 * MM))
I = pd.read_csv(S4 / "perturbation/GSE328709_contrasts.tsv", sep="\t"); I = I[I.celltype == "Microglia"]
pg = ["ifn_type1", "homeo_microglia", "dam_lipid", "mhc2_antigen", "nfkb_cytokine"]
ax = fig.add_axes([0.19, 0.60, 0.27, 0.32]); label(ax, "a", dx=-0.55); A = []
for cn, mfc, off in [("injury_effect_WT", c("TBI"), 0.15), ("injury_effect_KO", "white", -0.15)]:
    for i, p in enumerate(pg):
        r = I[(I.contrast == cn) & (I.programme == p)].iloc[0]; ci(ax, r.est, len(pg) - 1 - i + off, r.lo, r.hi, c("TBI"), mfc=mfc); A.append(dict(contrast=cn, programme=p, est=r.est, lo=r.lo, hi=r.hi))
zero(ax); ax.set_yticks(range(len(pg))[::-1]); ax.set_yticklabels([PL[p] for p in pg], fontsize=7); ax.set_xlabel("TBI 7 d − control\n(log$_2$ score)"); ax.set_title("Microglial $\\it{Ifnar1}$ KO", fontsize=7, pad=8)
ax.plot([], [], "o", color=c("TBI"), label="WT (4 v 3)"); ax.plot([], [], "o", mfc="white", color=c("TBI"), label="KO (3 v 3)"); ax.legend(frameon=False, fontsize=7, loc="lower right", handletextpad=0.2, borderaxespad=0.2)
K = pd.read_csv(S4 / "perturbation/GSE276182_contrasts.tsv", sep="\t"); K = K[(K.celltype == "Astrocyte") & (K.mutant == "IKK2_LoF") & (K.programme == "nfkb_cytokine")]
ax = fig.add_axes([0.70, 0.60, 0.27, 0.32]); label(ax, "b", dx=-0.62)
cs = ["injury_effect_Control", "injury_effect_IKK2_LoF", "mutant_minus_control_in_TBI"]; K = K.set_index("contrast").loc[cs].reset_index()
forest(ax, ["CHI − sham, control", "CHI − sham, IKK2 LoF", "LoF − control (CHI)"], K.est.values, K.lo.values, K.hi.values, c("flow"))
ax.set_xlabel("Astrocyte NF-κB\n(log$_2$ score)"); ax.set_title("Astrocyte IKK2 LoF", fontsize=7, pad=8)
X = pd.read_csv(S4 / "stage4c/il1_plx_contrasts.tsv", sep="\t")
a = X[(X.dataset == "GSE228309") & (X.programme == "nfkb_cytokine") & X.contrast.isin(["injury_vehicle_minus_sham", "anakinra_minus_vehicle"])].set_index("contrast").loc[["injury_vehicle_minus_sham", "anakinra_minus_vehicle"]].reset_index()
ax = fig.add_axes([0.19, 0.12, 0.27, 0.26]); label(ax, "c", dx=-0.55)
forest(ax, ["CCI − sham", "Anakinra − vehicle"], a.est.values, a.lo.values, a.hi.values, c("neutral")); ax.set_xlabel("Bulk NF-κB\n(log$_2$ score)"); ax.set_title("Anakinra", fontsize=7, pad=8)
R = X[(X.dataset == "GSE196121") & X.programme.isin(["homeo_microglia", "dam_lipid", "ifn_type1", "mhc2_antigen", "nfkb_cytokine", "reactive_astro_pan"])]
R = R.set_index("programme").loc[["homeo_microglia", "dam_lipid", "ifn_type1", "mhc2_antigen", "nfkb_cytokine", "reactive_astro_pan"]].reset_index()
ax = fig.add_axes([0.70, 0.09, 0.27, 0.31]); label(ax, "d", dx=-0.62)
forest(ax, [PL[p] for p in R.programme], R.est.values, R.lo.values, R.hi.values, [c(p) for p in R.programme]); ax.axvspan(-0.5, 0.5, color="#F0F0F0", zorder=0, lw=0)
ax.set_xlabel("Repopulated − vehicle\n(log$_2$ score)"); ax.set_title("Separate comparison (not a positive-control test):\nrepopulated vs vehicle microglia, 30 d", fontsize=7, pad=4, loc="right"); ax.set_xlim(-0.6, 0.6)
fig.text(0.02, 0.985, "a–c  Inconclusive perturbation tests: prespecified positive-control readings not met", fontsize=7, fontweight="bold", va="top", color="#333333")
save(fig, "FigS4", {"a": pd.DataFrame(A), "b": K, "c": a, "d": R})
