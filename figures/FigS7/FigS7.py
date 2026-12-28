#!/usr/bin/env python3
"""Supplementary Figure 7. Human data (exploratory, inconclusive) and the within-laboratory cells vs nuclei comparison (mouse).
Sources: stage4d/human_GSE294775_programmes.tsv (orbitofrontal cortex snRNA, chronic TBI vs control donors, donor
pseudobulk of authors' Micro-PVM nuclei); human/GSE162955_programme_effects.tsv (stroke infarct core vs contralateral,
paired donors, microarray; tissue level); assay/dostalova_assay_contrasts.tsv (pMCAO 7 d, microglia, 2 v 2 per preparation).
a  human chronic TBI microglia (6 v 7 donors; age-adjusted shown open);
b  mouse pMCAO 7 d, microglial injury effects by preparation (live cells, live nuclei, fixed nuclei).
The former panel b (human infarct-core microarray GSE162955; tissue level, uninformative) was removed in D88; its values remain
in Table S10 and the Results text."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start()
pg = ["homeo_microglia", "dam_lipid", "ifn_type1", "mhc2_antigen", "nfkb_cytokine", "complement"]
fig = plt.figure(figsize=(W2, 82 * MM))
H = pd.read_csv(S4D / "human_GSE294775_programmes.tsv", sep="\t"); H = H[H.analysis == "Micro-PVM (l2, primary)"].set_index("programme").reindex(pg).dropna(subset=["est"]).reset_index(); pg = list(H.programme)   # MHC-II and NF-kB: < 4 genes, not scorable
ax = fig.add_axes([0.20, 0.30, 0.22, 0.56]); label(ax, "a", dx=-0.62)
y = np.arange(len(pg))[::-1]
for yi, r in zip(y, H.itertuples()):
    ci(ax, r.est, yi + 0.12, r.lo, r.hi, c("human"), marker="s"); ci(ax, r.age_adj_est, yi - 0.12, r.age_adj_lo, r.age_adj_hi, c("human"), marker="s", mfc="white")
zero(ax); ax.set_yticks(y); ax.set_yticklabels([PL[p] for p in pg], fontsize=7); ax.set_xlabel("Chronic TBI − control\n(log$_2$ score)"); ax.set_title("Human chronic TBI, cortex snRNA-seq", fontsize=7, pad=2)
ax.plot([], [], "s", color=c("human"), ms=3, label="Unadjusted"); ax.plot([], [], "s", mfc="white", color=c("human"), ms=3, label="Age-adjusted")
ax.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.0, 1.0), handletextpad=0.3)
A = pd.read_csv(S4 / "assay/dostalova_assay_contrasts.tsv", sep="\t"); A = A[(A.counting == "inex") & A.contrast.str.startswith("injury_effect")]
pp = ["homeo_microglia", "dam_lipid", "ifn_type1", "nfkb_cytokine"]
ax = fig.add_axes([0.72, 0.30, 0.25, 0.56]); label(ax, "b", dx=-0.62)
for j, (cn, lab, col) in enumerate([("injury_effect_LiveCells", "Live cells", c("scRNA")), ("injury_effect_LiveNuclei", "Live nuclei", c("snRNA")), ("injury_effect_FixedNuclei", "Fixed nuclei", "#8C8C8C")]):
    g = A[A.contrast == cn].set_index("programme").reindex(pp)
    for i, p in enumerate(pp): ci(ax, g.loc[p, "est"], len(pp) - 1 - i + (1 - j) * 0.2, g.loc[p, "lo"], g.loc[p, "hi"], col)
    ax.plot([], [], "o", color=col, label=lab)
zero(ax); ax.set_yticks(range(len(pp))[::-1]); ax.set_yticklabels([PL[p] for p in pp], fontsize=7); ax.set_xlim(-6, 8); ax.set_xticks([-5, 0, 5])
ax.set_xlabel("pMCAO 7 d − sham, microglia\n(log$_2$ score; 2 v 2)"); ax.legend(frameon=False, fontsize=7, loc="upper right", bbox_to_anchor=(1.02, -0.30), ncol=3, columnspacing=0.8, handletextpad=0.2); ax.set_title("Mouse cells vs nuclei", fontsize=7, pad=2)
save(fig, "FigS7", {"a": H, "b": A[A.programme.isin(pp)]})
