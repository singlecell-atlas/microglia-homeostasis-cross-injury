#!/usr/bin/env python3
"""Figure 2. A shared acute glial transcriptional programme after TBI and focal ischaemia (mouse; acute window).
Source: results/discovery_s3_comparators/category_meta_regression.tsv (157 programme x cell-type summaries; DL/HK category
means; meta-regression difference) and gene_delta.tsv.gz (gene-level category means).
a  TBI vs ischaemia category means for every programme x cell type (shared criterion met: filled);
b  laboratory-level effects of the shared microglial and astrocyte programmes (4 TBI, 5 ischaemia laboratories);
c  ischaemia - TBI difference with 95% CI (meta-regression, HK, k-2 df) for selected programmes;
d  gene-level category means in microglia (hexbin; all genes tested in both categories)."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start()
M = pd.read_csv(RES / "discovery_s3_comparators/category_meta_regression.tsv", sep="\t")
G = pd.read_csv(RES / "discovery_s3_comparators/gene_delta.tsv.gz", sep="\t")
fig = plt.figure(figsize=(W2, 160 * MM))
# a
ax = fig.add_axes([0.08, 0.58, 0.28, 0.36]); label(ax, "a")
cts = ["Microglia", "Astrocyte", "Oligodendrocyte", "OPC", "Endothelial", "Pericyte"]
for ct in cts:
    x = M[M.celltype == ct]
    ax.scatter(x.tbi_mean, x.isc_mean, s=10, facecolor=np.where(x.shared, c(ct), "white"), edgecolor=c(ct), lw=0.6, label=ct, zorder=3)
lim = [-1.5, 4]; ax.plot(lim, lim, color="#BBBBBB", lw=0.5, zorder=0); zero(ax, "x"); zero(ax, "y"); ax.set_xlim(lim); ax.set_ylim(lim); ax.set_xticks(range(-1, 5)); ax.set_yticks(range(-1, 5))   # same visible ticks; drops off-limit tick objects
ax.set_xlabel("TBI category mean (log$_2$, 4 laboratories)"); ax.set_ylabel("Ischemia category mean\n(log$_2$, 5 laboratories)")
ax.legend(frameon=False, fontsize=7, loc="upper left", handletextpad=0.2, borderaxespad=0.2)
ax.text(3.9, -1.35, f"Filled: shared ({int(M.shared.sum())}/{len(M)})", ha="right", fontsize=7)
# b
core = [("Microglia", "nfkb_cytokine"), ("Microglia", "dam_lipid"), ("Microglia", "complement"), ("Microglia", "glycolysis"), ("Microglia", "ribosome_biogenesis"),
        ("Microglia", "homeo_microglia"), ("Microglia", "ifn_type1"), ("Microglia", "mhc2_antigen"),
        ("Astrocyte", "reactive_astro_pan"), ("Astrocyte", "nfkb_cytokine"), ("Astrocyte", "dam_lipid"), ("Astrocyte", "homeo_astrocyte")]
labs = ["e_Jha_Pitt", "e_Ji_Petretto", "e_Dietrich_Miami", "e_Yang_UCLA", "e_Hao_GSE174574", "e_Lv_GSE245386", "e_Dong_GSE332910", "e_ZhangW_GSE349751", "e_LiP_GSE319066"]
labn = ["Jha", "Ji (sn)", "Dietrich", "Yang", "Hao", "Lv", "Dong (sn)", "Zhang W", "Li P"]
H = np.array([[M[(M.celltype == a) & (M.programme == b)][l].iloc[0] for l in labs] for a, b in core])
ax = fig.add_axes([0.605, 0.58, 0.29, 0.36]); label(ax, "b", dx=-0.62)
im = ax.imshow(H, cmap="RdBu_r", vmin=-4, vmax=4, aspect="auto")
ax.set_xticks(range(len(labn))); ax.set_xticklabels(labn, rotation=90, ha="center", fontsize=7)
ax.set_yticks(range(len(core))); ax.set_yticklabels([f"{'MG' if a == 'Microglia' else 'AS'} · {PL[b]}" for a, b in core], fontsize=7)
ax.axvline(3.5, color="white", lw=1.5); ax.axhline(7.5, color="white", lw=1.5)
for i, (a, b) in enumerate(core):
    if bool(M[(M.celltype == a) & (M.programme == b)].shared.iloc[0]): ax.text(len(labs) - 0.1, i, "•", va="center", ha="center", fontsize=7)
ax.text(len(labs) - 0.1, -0.6, "Shared", ha="center", fontsize=7, rotation=90, va="bottom"); ax.text(1.5, -0.9, "TBI", ha="center", fontsize=7, color=c("TBI"), fontweight="bold"); ax.text(6, -0.9, "Ischemia", ha="center", fontsize=7, color=c("Ischaemia"), fontweight="bold")
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.08); cb.set_label("Program effect (log$_2$)", fontsize=7); cb.ax.tick_params(labelsize=7)
ax.tick_params(length=0)
# c
sel = [("Microglia", "nfkb_cytokine"), ("Microglia", "dam_lipid"), ("Microglia", "homeo_microglia"), ("Microglia", "ifn_type1"), ("Microglia", "mhc2_antigen"),
       ("Microglia", "proliferation"), ("Astrocyte", "reactive_astro_pan"), ("Astrocyte", "nfkb_cytokine"), ("Astrocyte", "homeo_astrocyte")]
Cc = pd.concat([M[(M.celltype == a) & (M.programme == b)] for a, b in sel])
ax = fig.add_axes([0.24, 0.08, 0.24, 0.38]); label(ax, "c", dx=-0.75)
y = np.arange(len(Cc))[::-1]
for yi, r in zip(y, Cc.itertuples()): ci(ax, r.delta, yi, r.d_lo, r.d_hi, c(r.celltype), marker="o" if r.shared else "o", mfc=c(r.celltype) if r.shared else "white")
ax.axvspan(-0.5, 0.5, color="#F0F0F0", zorder=0, lw=0); zero(ax)
ax.set_yticks(y); ax.set_yticklabels([f"{'MG' if r.celltype == 'Microglia' else 'AS'} · {PL[r.programme]}" for r in Cc.itertuples()], fontsize=7)
ax.set_xlabel("Ischemia − TBI (log$_2$, 95% CI)"); figstyle.symmetric(ax, x=True)
# d
g = G[(G.celltype == "Microglia")].dropna(subset=["tbi_mean", "isc_mean"])
ax = fig.add_axes([0.62, 0.08, 0.30, 0.38]); label(ax, "d")
hb = ax.hexbin(g.tbi_mean, g.isc_mean, gridsize=45, cmap="Blues", bins="log", mincnt=1, extent=(-4, 6, -4, 6), linewidths=0)
r = g[g.replicated]; ax.scatter(r.tbi_mean, r.isc_mean, s=2, color=c("Microglia"), lw=0, label=f"Replicated in the\noriginal TBI analysis\n(n = {len(r)})")
ax.plot([-4, 6], [-4, 6], color="#BBBBBB", lw=0.5); ax.set_xlim(-4, 6); ax.set_ylim(-4, 6)
from scipy.stats import spearmanr
ax.text(-3.7, 5.4, f"Spearman ρ = {spearmanr(g.tbi_mean, g.isc_mean)[0]:.2f}\n{len(g):,} genes", fontsize=7, va="top")
ax.set_xlabel("Microglia, TBI mean log$_2$FC"); ax.set_ylabel("Microglia, ischemia mean log$_2$FC"); ax.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(0.0, 0.83), handletextpad=0.3, markerscale=3)
cb = fig.colorbar(hb, ax=ax, fraction=0.04, pad=0.02); cb.set_label("Genes (log)", fontsize=7); cb.ax.tick_params(labelsize=7)
save(fig, "Fig2", {"a_c": M[["celltype", "programme", "tbi_mean", "tbi_lo", "tbi_hi", "isc_mean", "isc_lo", "isc_hi", "delta", "d_lo", "d_hi", "d_fdr", "shared"]],
                   "b": pd.DataFrame(H, columns=labn).assign(celltype=[a for a, b in core], programme=[b for a, b in core]), "d": g[["gene", "tbi_mean", "isc_mean", "replicated"]]})
