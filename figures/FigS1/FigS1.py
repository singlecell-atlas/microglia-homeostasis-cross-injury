#!/usr/bin/env python3
"""Supplementary Figure 1. Original four-laboratory TBI replication analysis, cell-state technical controls and sampling times.
Sources: results/core_markers_v4/tiers_by_celltype.tsv (v4 replication; partial conjunction, FDR < 0.05 within cell type);
results/discovery_s4/stage4d/cs_capture_annotation.tsv; results/discovery_s4/cellstate/cellstate_lab_effects.tsv and
stage4d/cs_lab_effects_with_validation.tsv (variants).
a  replicated gene x cell-type responses (>= 2 laboratories, before and after ambient subtraction) per cell type;
b  injured - control differences in microglial log UMI per cell and microglial fraction of annotated cells, per laboratory;
c  within-stratum microglial H shift under four analysis variants (primary; unresidualized; secreted genes removed from the
   reactive axis; macrophage-panel-high cells removed);
d  sampling times of every dataset (log scale; comma-listed times expanded; ranges shown by their end points; 0 h at a separate
   position), colored by data layer, marker by species (audit/species_design_audit.tsv)."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start()
FH = 225
fig = plt.figure(figsize=(W2, FH * MM))
def A(l, b, w, h): return fig.add_axes([l / 170, b / FH, w / 170, h / FH])   # positions in mm
T = pd.read_csv(RES / "core_markers_v4/tiers_by_celltype.tsv", sep="\t", index_col=0) if (RES / "core_markers_v4/tiers_by_celltype.tsv").exists() else None
ax = A(25, 182, 52, 34); label(ax, "a", dx=-0.44, dy=1.10)
T = T[T.FINAL > 0].sort_values("FINAL")
y = np.arange(len(T))
ax.barh(y, T.FINAL_up, color="#4D4D4D", height=0.7, label="Increased after injury"); ax.barh(y, -T.FINAL_down, color="#BDBDBD", height=0.7, label="Decreased after injury")
for yi, (ct, r) in zip(y, T.iterrows()): ax.text(r.FINAL_up + 15, yi, f"{int(r.FINAL)} ({int(r.FINAL_R3)})", va="center", fontsize=7)
ax.set_yticks(y); ax.set_yticklabels(T.index, fontsize=7); zero(ax); ax.set_xlim(-300, 800)
ax.set_xlabel("Replicated gene responses (decreased ← | → increased)"); ax.legend(frameon=False, fontsize=7, loc="lower right", handlelength=1.2, borderaxespad=0.2); ax.set_title("Total replicated in ≥ 2 laboratories (in brackets: ≥ 3)", fontsize=7, pad=2)
Cp = pd.read_csv(S4D / "cs_capture_annotation.tsv", sep="\t")
cat = {"TBI": "TBI", "Ischaemia": "Ischaemia", "StabWound": "StabWound", "TBI_val": "HeldOut"}
ax = A(108, 182, 27, 34); label(ax, "b", dx=-0.78, dy=1.10)
forest(ax, [LABN[l] for l in Cp.lab], Cp.d_log_umi.values, Cp.d_log_umi_lo.values, Cp.d_log_umi_hi.values, [c(cat[x]) for x in Cp.cat])
ax.set_xlabel("Δ log UMI per microglial cell"); figstyle.symmetric(ax, x=True)
ax2 = A(141, 182, 27, 34)
cp = Cp.dropna(subset=["d_mg_fraction"])
y = np.arange(len(Cp))[::-1]; m = dict(zip(Cp.lab, y))
for r in cp.itertuples(): ci(ax2, r.d_mg_fraction, m[r.lab], r.d_mg_fraction_lo, r.d_mg_fraction_hi, c(cat[r.cat]))
zero(ax2); ax2.set_yticks(y); ax2.set_yticklabels([]); ax2.set_xlabel("Δ microglial fraction"); figstyle.symmetric(ax2, x=True); ax2.set_ylim(ax.get_ylim())
L1 = pd.read_csv(S4 / "cellstate/cellstate_lab_effects.tsv", sep="\t"); L2 = pd.read_csv(S4D / "cs_lab_effects_with_validation.tsv", sep="\t")
L = pd.concat([L1[(L1.celltype == "Microglia") & (L1.quantity == "within")], L2[(L2.cat == "TBI_val") & (L2.quantity == "within")]])
labs = ["Jha_Pitt", "Dietrich_Miami", "Yang_UCLA", "Ji_Petretto", "Hao", "Lv", "ZhangW", "LiP", "Dong", "Ninkovic", "Hsieh_UCSF", "Newell_Iowa"]
var = [("primary", c("Pooled"), "o"), ("raw", "#7A7F85", "s"), ("ambientlight", c("translatome"), "^"), ("macro_excl", c("flow"), "D")]
ax = A(22, 131, 146, 29); label(ax, "c", dx=-0.135, dy=1.22)
for k, (v, col, mk) in enumerate(var):
    for i, lab in enumerate(labs):
        r = L[(L.lab == lab) & (L.variant == v)]
        if r.empty: continue
        r = r.iloc[0]; ci(ax, i + (k - 1.5) * 0.17, r.est, r.lo, r.hi, col, marker=mk, horizontal=False, ms=2.5)
    ax.plot([], [], mk, color=col, ms=3, label={"primary": "Primary", "raw": "Unresidualized", "ambientlight": "Secreted genes removed from R score", "macro_excl": "Macrophage-panel-high cells removed"}[v])
zero(ax, "y"); ax.set_xticks(range(len(labs))); ax.set_xticklabels([LABN[l].replace("Ninkovic (", "Ninkovic\n(") for l in labs], fontsize=7, rotation=30, ha="right", rotation_mode="anchor")
ax.set_ylabel("Within-stratum H-score shift\n(control-cell SD)"); ax.legend(frameon=False, fontsize=7, ncol=4, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0, handletextpad=0.2, columnspacing=0.9, handlelength=1.2)

# ---- d sampling times of every dataset (moved from crossinjury_v1 Figure 1c)
TA = pd.read_csv(P / "metadata/species_design_audit.tsv", sep="\t")
def layer(t):
    t = t.lower()
    for k, v in [("visium", "spatial"), ("ribotag", "translatome"), ("flow", "flow"), ("immuno", "histology"), ("proteomics", "proteomics"),
                 ("microarray", "bulkRNA"), ("bulk rna", "bulkRNA"), ("snrna", "snRNA"), ("scrna", "scRNA")]:
        if k in t: return v
    return "other"
TA["layer"] = [layer(t) if not ("scrna" in t.lower() and "snrna" in t.lower()) else "scRNA" for t in TA.technology]
import re
def hours(t):
    """all times in a free-text time field; comma lists such as '1, 7, 28 d' are expanded; ranges keep their end points."""
    out = []
    for m_ in re.finditer(r"(\d+(?:\s*,\s*\d+)*)\s*(h|d|months?)\b", str(t)):
        u = m_.group(2)
        for v_ in re.findall(r"\d+", m_.group(1)):
            v_ = float(v_); out.append(v_ if u == "h" else v_ * 24 if u == "d" else v_ * 24 * 30)
    return out
Ht = pd.DataFrame([dict(accession=r.accession, layer=r.layer, species=r.species, hours=h) for r in TA.itertuples() for h in hours(r.time)])
ax = A(27, 13, 98, 100); label(ax, "d", dx=-0.25, dy=1.035)
order = Ht.groupby("accession").hours.min().sort_values().index.tolist(); yy = {a: i for i, a in enumerate(order)}; mk = {"mouse": "o", "rat": "^", "human": "s"}
Ht["x"] = Ht.hours.clip(lower=1)   # 0 h (baseline sample) drawn at the separate '0 h' position
for r in Ht.itertuples(): ax.plot(r.x, yy[r.accession], mk[r.species], color=c(r.layer), ms=3.0, mec="white", mew=0.3)
for a in order:
    h = Ht[Ht.accession == a].x
    if len(h) > 1: ax.plot([h.min(), h.max()], [yy[a]] * 2, color="#CCCCCC", lw=0.6, zorder=0)
ax.set_xscale("log"); ax.set_xticks([1, 3, 24, 72, 168, 720, 5760]); ax.set_xticklabels(["0 h", "3 h", "1 d", "3 d", "7 d", "30 d", "8 mo"], fontsize=7); ax.minorticks_off()
ax.axvline(1.7, color="#DDDDDD", lw=0.5, ls=":")
ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=7); ax.set_ylim(len(order) - .5, -.5); ax.set_xlabel("Time after injury"); ax.set_title("Sampling times of every dataset", fontsize=7, pad=2)
LAYN = {"scRNA": "scRNA-seq", "snRNA": "snRNA-seq", "spatial": "Spatial (Visium)", "translatome": "RiboTag", "bulkRNA": "Bulk RNA", "proteomics": "Proteomics", "flow": "Flow cytometry", "histology": "Histology"}
hd = [plt.Line2D([], [], marker="o", ls="", color=c(l), ms=3.5, label=LAYN[l]) for l in LAYN] + [plt.Line2D([], [], marker=m_, ls="", color="#555555", ms=3.5, label=sp) for sp, m_ in mk.items()]
ax.legend(handles=hd, frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.02, 1.0))
def prune(a):   # fix ticks to those already shown, so off-axis locator ticks are not counted as text (display unchanged)
    for get, setter, lim in ((a.get_xticks, a.set_xticks, a.get_xlim()), (a.get_yticks, a.set_yticks, a.get_ylim())):
        lo, hi = min(lim), max(lim); t = get(); keep = [v for v in t if lo - 1e-9 <= v <= hi + 1e-9]
        if len(keep) != len(t):
            setter(keep)
fig.canvas.draw()
for a in fig.axes: prune(a)
save(fig, "FigS1", {"d": Ht, "a": T.reset_index(), "b": Cp, "c": L[L.lab.isin(labs)][["lab", "variant", "est", "lo", "hi", "n_inj", "n_ctl"]]})
