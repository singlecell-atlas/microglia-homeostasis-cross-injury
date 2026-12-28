#!/usr/bin/env python3
"""Supplementary Figure 9. Decomposition diagnostics (post-review, D90 plan family B).
Sources: results/discovery_s6/s6_B2_R_densities.tsv and s6_B2_overlap.tsv (reactive-score distributions of injured and control
microglia, pooled cells, per laboratory; control 95th percentile = lower edge of the open-ended top stratum; overlap coefficient);
s6_B4_worked_example.tsv (one injured animal of the representative TBI dataset, chosen by a fixed rule: median total shift).
a  R-score densities, injured vs control, all 12 laboratories;
b  worked example: per-stratum fractions and mean H scores of the example animal and of the control reference, and the
   within-stratum and composition terms that sum to the components (remainder shown)."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start(); R6 = RES / "discovery_s6"
D = pd.read_csv(R6 / "s6_B2_R_densities.tsv", sep="\t"); O = pd.read_csv(R6 / "s6_B2_overlap.tsv", sep="\t").set_index("lab")
labs = list(O.index)
fig = plt.figure(figsize=(W2, 185 * MM))
for i, lab in enumerate(labs):
    r, cc = divmod(i, 4); ax = fig.add_axes([0.065 + cc * 0.237, 0.765 - r * 0.19, 0.185, 0.115])
    g = D[D.lab == lab]; x = (g.bin_left + g.bin_right) / 2
    ax.fill_between(x, g.density_control, step="mid", color="#9E9E9E", alpha=0.5, lw=0); ax.step(x, g.density_injured, where="mid", color=c(O.loc[lab, "cat"] if O.loc[lab, "cat"] != "TBI_val" else "HeldOut"), lw=0.8)
    ax.axvline(g.top_cut.iloc[0], color="#333333", lw=0.5, ls="--")
    ax.set_title(f"{LABN[lab]}\nOVL {O.loc[lab, 'R_overlap_coefficient']:.2f}; top {100 * O.loc[lab, 'frac_inj_cells_top']:.0f}%", fontsize=7, pad=1.5)
    ax.set_yticks([]); ax.tick_params(labelsize=7); ax.xaxis.set_major_locator(plt.MaxNLocator(5, integer=True))
    xl = ax.get_xlim(); ax.set_xticks([t for t in ax.get_xticks() if xl[0] <= t <= xl[1]]); ax.set_xlim(xl)
    if r == 2: ax.set_xlabel("R score", fontsize=7)
    if i == 0: label(ax, "a", dx=-0.25, dy=0.75)
fig.text(0.065, 0.985, "Grey, control microglia; line, injured microglia; dashed, control 95th percentile (top stratum).\nOVL, overlap coefficient; top, % of injured cells in the top stratum.", fontsize=7, va="top")
W = pd.read_csv(R6 / "s6_B4_worked_example.tsv", sep="\t"); Ws = W[W.stratum != "sum"].copy(); Wsum = W[W.stratum == "sum"].iloc[0]; s = np.arange(1, 7)
ax = fig.add_axes([0.085, 0.06, 0.25, 0.17]); label(ax, "b", dx=-0.25)
ax.bar(s - 0.2, Ws.p_ref, 0.38, color="#9E9E9E", label="Control reference"); ax.bar(s + 0.2, Ws.p_animal, 0.38, color=c("TBI"), label="Example injured animal")
ax.set_xticks(s); ax.set_xlabel("R-score stratum (control percentiles)"); ax.set_ylabel("Fraction of cells"); ax.legend(frameon=False, fontsize=7, loc="upper left")
ax = fig.add_axes([0.43, 0.06, 0.22, 0.17])
ax.plot(s, Ws.mean_H_ref.astype(float), "o-", color="#9E9E9E", ms=3, lw=0.8, label="Control reference"); ax.plot(s, Ws.mean_H_animal.astype(float), "o-", color=c("TBI"), ms=3, lw=0.8, label="Example animal")
zero(ax, "y"); ax.set_xticks(s); ax.set_xlabel("R-score stratum"); ax.set_ylabel("Mean H score (control-cell SD)")
ax = fig.add_axes([0.745, 0.06, 0.22, 0.17])
ax.bar(s - 0.2, Ws.within_term.astype(float), 0.38, color=c("TBI"), label="Within term"); ax.bar(s + 0.2, Ws.composition_term.astype(float), 0.38, color="#BDBDBD", label="Composition term")
zero(ax, "y"); ax.set_xticks(s); ax.set_xlabel("R-score stratum"); ax.set_ylabel("Contribution (control-cell SD)"); ax.legend(frameon=False, fontsize=7, loc="lower left")
ax.set_title(f"Total {Wsum.total:.2f} = within {Wsum.within_term:.2f}\n+ composition {Wsum.composition_term:.2f} + remainder {Wsum.remainder:.3f}".replace("-", "−"), fontsize=7, pad=6)
save(fig, "FigS9", {"a_densities": D, "a_overlap": O.reset_index(), "b": W})
