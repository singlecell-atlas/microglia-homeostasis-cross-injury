#!/usr/bin/env python3
"""Figure 1. Study design and the cellular landscape of two representative single-cell datasets (mouse).
a  analysis architecture (study-design schematic; boxes = analysis roles; no biological mechanism is depicted);
b  datasets by data layer and injury category (number of datasets; independent producing groups in brackets);
   counts from metadata/species_design_audit.tsv;
c,d  UMAP of the cells captured in the representative TBI dataset (GSE269748, Jha laboratory; CCI 24 h) and the representative
   ischemia dataset (GSE174574, Hao laboratory; MCAO 24 h), colored by the annotation used throughout (display groups only).
   Representative = the dataset with the most animals per arm in its category among whole-cell scRNA-seq datasets with
   individual animals as units (criterion fixed before plotting; not chosen by effect size). UMAP from the stored PCA
   (visualization only; results/glia_viz/<study>/log.json);
e  marker dot plot (scaled mean log-normalized expression; dot area = fraction of cells with expression > 0) per annotated
   cell type with >= 200 cells in each dataset (unassigned, neuronal and ependymal rows omitted for clarity; full values in source data);
f  annotated-cell composition per animal (primary-test animals only), control vs injured."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
from matplotlib.patches import FancyBboxPatch
start()
T = pd.read_csv(P / "metadata/species_design_audit.tsv", sep="\t")
def layer(t):
    t = t.lower()
    for k, v in [("visium", "spatial"), ("ribotag", "translatome"), ("flow", "flow"), ("immuno", "histology"), ("proteomics", "proteomics"),
                 ("microarray", "bulkRNA"), ("bulk rna", "bulkRNA"), ("snrna", "snRNA"), ("scrna", "scRNA")]:
        if k in t: return v
    return "other"
T["layer"] = [layer(t) if not ("scrna" in t.lower() and "snrna" in t.lower()) else "scRNA" for t in T.technology]
def cat(r):
    s = r.injury_category.lower()
    if "human" in s: return "Human"
    if "neonatal" in s: return "Neonatal HI"
    if "ischaem" in s: return "Focal ischemia"
    if "stab" in s: return "Stab wound"
    return "TBI"
T["cat"] = T.apply(cat, axis=1)
REP = [("GSE269748", "Jha_Pitt", "TBI: CCI 24 h (GSE269748)", "Jha"), ("GSE174574", "Hao", "Ischemia: MCAO 24 h (GSE174574)", "Hao")]
H = 200 * MM; fig = plt.figure(figsize=(W2, H))
# ---- a: architecture schematic
ax = fig.add_axes([0.01, 0.865, 0.98, 0.12]); ax.set_xlim(0, 100); ax.set_ylim(19, 40); ax.axis("off"); label(ax, "a", dx=0.012, dy=0.96)
def box(x, y, w, h, title, body, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc="white", ec=col, lw=0.9))
    ax.text(x + w / 2, y + h - 1.8, title, ha="center", va="top", fontsize=7, fontweight="bold", color=col)
    ax.text(x + w / 2, y + h - 6.5, body, ha="center", va="top", fontsize=6, linespacing=1.3)
def arrow(x0, y0, x1, y1): ax.annotate("", (x1, y1), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.7, color="#555555"))
box(1, 21, 21, 17, "Discovery: TBI", "4 laboratories\nsc/snRNA-seq", c("TBI"))
box(27, 21, 21, 17, "Second injury category", "5 focal ischemia + 1 stab wound\nplan fixed before data opened", c("Ischaemia"))
box(53, 21, 21, 17, "Validation TBI laboratories", "2 laboratories\nprespecified readings\n(direction already known)", c("HeldOut"))
box(79, 21, 20, 17, "Orthogonal layers", "RiboTag, spatial, perturbation,\nproteomics, flow cytometry,\nhistology", c("translatome"))
arrow(22.5, 29.5, 26.5, 29.5); arrow(48.5, 29.5, 52.5, 29.5); arrow(74.5, 29.5, 78.5, 29.5)
# ---- b: layer x category matrix
LAY = ["scRNA", "snRNA", "spatial", "translatome", "bulkRNA", "proteomics", "flow", "histology"]
LAYN = {"scRNA": "scRNA-seq", "snRNA": "snRNA-seq", "spatial": "Spatial (Visium)", "translatome": "RiboTag", "bulkRNA": "Bulk RNA", "proteomics": "Proteomics", "flow": "Flow cytometry", "histology": "Histology"}
CATS = ["TBI", "Focal ischemia", "Stab wound", "Neonatal HI", "Human"]
M = T.groupby(["cat", "layer"]).agg(n=("accession", "size"), g=("independence_group", "nunique")).reset_index()
ax = fig.add_axes([0.105, 0.535, 0.29, 0.235]); label(ax, "b", dx=-0.30, dy=1.10)
for i, ct in enumerate(CATS):
    for j, l in enumerate(LAY):
        r = M[(M.cat == ct) & (M.layer == l)]
        if r.empty: ax.add_patch(plt.Rectangle((j - .45, i - .45), .9, .9, fc="#F4F4F4", ec="none")); continue
        n, g = int(r.n.iloc[0]), int(r.g.iloc[0])
        ax.add_patch(plt.Rectangle((j - .45, i - .45), .9, .9, fc=c(l), ec="none", alpha=min(1, .35 + .12 * n)))
        ax.text(j, i, f"{n}\n({g})", ha="center", va="center", fontsize=5)
ax.set_xlim(-.5, len(LAY) - .5); ax.set_ylim(len(CATS) - .5, -.5); ax.set_xticks(range(len(LAY))); ax.set_xticklabels([LAYN[l] for l in LAY], rotation=45, ha="right", fontsize=6)
ax.set_yticks(range(len(CATS))); ax.set_yticklabels(CATS, fontsize=6); ax.tick_params(length=0)
for s in ax.spines.values(): s.set_visible(False)
ax.set_title("Datasets (independent producing groups)", fontsize=6, pad=3)
# ---- c,d: tissue UMAPs
data = {"b": M}; QA = {}
for k, (S, lab, title, short) in enumerate(REP):
    U = pd.read_csv(VIZ / S / "tissue_umap.tsv.gz", sep="\t"); U["grp"] = U.celltype.map(ctg)
    ax = fig.add_axes([0.45 + k * 0.28, 0.52, 0.25, 0.27]); label(ax, "cd"[k], dx=-0.02, dy=1.06)
    rng = np.random.default_rng(0); U = U.iloc[rng.permutation(len(U))]
    ax.scatter(U.x, U.y, s=0.25, c=[ctg_color(g) for g in U.grp], lw=0, rasterized=True)
    placed = []; span = U.y.max() - U.y.min()
    for g, d in sorted(U.groupby("grp"), key=lambda t: -len(t[1])):
        if len(d) < 0.02 * len(U) or g == "Other": continue
        from sklearn.cluster import DBSCAN   # label at the median of the group's largest spatially contiguous clump (display only)
        dd = d.sample(min(len(d), 4000), random_state=0); lab_ = DBSCAN(eps=0.025 * span, min_samples=15).fit_predict(dd[["x", "y"]].values)
        big = pd.Series(lab_[lab_ >= 0]).value_counts().index[0] if (lab_ >= 0).any() else -1
        if big < 0 or (lab_ == big).mean() < 0.6: continue   # only coherent groups are direct-labelled; all groups are in the legend
        lx, ly = dd.x[lab_ == big].median(), dd.y[lab_ == big].median()
        if any(abs(ly - py) < 0.06 * span and abs(lx - px) < 0.35 * span for px, py in placed): continue
        placed.append((lx, ly))
        ax.text(lx, ly, CTGN[g], fontsize=6, ha="center", va="center", color="#1A1A1A",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))
    umap_ax(ax, U[["x", "y"]].values); ax.set_title(title, fontsize=6, pad=2)
    ax.text(1.0, -0.02, f"{len(U):,} cells shown (per-sample subsample)", transform=ax.transAxes, ha="right", va="top", fontsize=5, color="#555555")
    data["cd_" + S] = U[["cell", "sample", "condition", "celltype", "grp", "x", "y"]]   # exact plotted coordinates
# ---- e: marker dot plot
MK = [("Microglia", ["P2ry12", "Tmem119", "Sall1"]), ("MacMono", ["Ms4a7", "Ccr2", "Ly6c2"]), ("Neutrophil", ["S100a8"]), ("OtherImmune", ["Cd3e"]),
      ("Endothelial", ["Cldn5", "Pecam1"]), ("Mural", ["Rgs5", "Dcn"]), ("Astrocyte", ["Aqp4", "Gfap"]), ("OligoLineage", ["Plp1", "Pdgfra"])]
genes = [g for _, gs in MK for g in gs]
ax = fig.add_axes([0.16, 0.085, 0.41, 0.33]); label(ax, "e", dx=-0.30, dy=1.06)
rows, yl, yc = [], [], []
for S, lab, title, short in REP:
    D = pd.read_csv(VIZ / S / "markers_dot.tsv", sep="\t", index_col=0); D = D[(D.n_cells >= 200) & ~D.index.isin(["Unknown", "Neuron_In", "Neuron_pan", "Ependymal", "Erythrocyte"])]
    D = D.loc[sorted(D.index, key=lambda x: (CTG_ORDER.index(ctg(x)), x))]
    for ct in D.index:
        yl.append(ct.replace('_', ' ')); yc.append(ctg_color(ctg(ct)))
        for g in genes: rows.append(dict(study=S, celltype=ct, n_cells=int(D.loc[ct, "n_cells"]), gene=g, mean=D.loc[ct, f"mean|{g}"], frac=D.loc[ct, f"frac|{g}"]))
E = pd.DataFrame(rows); E["y"] = E.groupby(["study", "celltype"], sort=False).ngroup()
E["scaled"] = E.groupby("gene")["mean"].transform(lambda v: v / v.max() if v.max() > 0 else v)
sc = ax.scatter([genes.index(g) for g in E.gene], E.y, s=E.frac * 26, c=E.scaled, cmap="Blues", vmin=0, vmax=1, lw=0.2, edgecolors="#888888")
ny = E.y.max() + 1; ax.set_ylim(ny - .5, -.5); ax.set_xlim(-.6, len(genes) - .4)
ax.set_yticks(range(ny)); ax.set_yticklabels(yl, fontsize=5); ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=90, fontsize=6, style="italic")
split = E[E.study == REP[0][0]].y.max() + .5; ax.axhline(split, color="#999999", lw=0.5)
for (y0_, y1_), nm in [((-0.4, split - 0.1), "TBI (Jha)"), ((split + 0.1, ny - 0.6), "Ischemia (Hao)")]:   # dataset blocks (row labels = cell types)
    ax.annotate("", xy=(-0.255, y0_), xytext=(-0.255, y1_), xycoords=("axes fraction", "data"), textcoords=("axes fraction", "data"),
                arrowprops=dict(arrowstyle="-", lw=0.6, color="#555555"), annotation_clip=False)
    ax.text(-0.275, (y0_ + y1_) / 2, nm, transform=ax.get_yaxis_transform(), rotation=90, ha="right", va="center", fontsize=6)
x0 = 0
for grp, gs in MK:
    ax.plot([x0 - .3, x0 + len(gs) - .7], [-0.95] * 2, color=ctg_color(grp), lw=1.6, clip_on=False, solid_capstyle="butt"); x0 += len(gs)
ax.tick_params(length=1.5)
cax = fig.add_axes([0.60, 0.27, 0.009, 0.09]); cb = fig.colorbar(sc, cax=cax); cb.set_label("Scaled mean\nexpression", fontsize=5); cb.ax.tick_params(labelsize=5, length=1.5)
for f_ in [0.25, 0.5, 1.0]: ax.scatter([], [], s=f_ * 26, c="#BBBBBB", lw=0.2, edgecolors="#888888", label=f"{int(f_ * 100)}%")
ax.legend(title="Cells\nexpressing", title_fontsize=5, fontsize=5, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 0.45), labelspacing=0.6)
data["e"] = E.drop(columns="y")
# ---- f: composition per animal
ax2 = [fig.add_axes([0.725, 0.25, 0.26, 0.125]), fig.add_axes([0.725, 0.065, 0.26, 0.125])]
for k, (S, lab, title, short) in enumerate(REP):
    ax = ax2[k]
    C = pd.read_csv(VIZ / S / "composition.tsv", sep="\t", index_col=0); units = pd.read_csv(VIZ / S / "microglia_cells.tsv.gz", sep="\t").groupby("unit").injured.first()
    C = C.loc[units.index]; G = C.T.groupby(C.columns.map(ctg)).sum().T; G = G.div(G.sum(1), axis=0)[[g for g in CTG_ORDER if g in G.columns]]
    order = list(units[~units].index) + list(units[units].index); G = G.loc[order]
    bottom = np.zeros(len(G))
    for g in G.columns:
        ax.bar(range(len(G)), G[g], bottom=bottom, color=ctg_color(g), width=0.86, lw=0); bottom += G[g].values
    nc = int((~units).sum()); ax.axvline(nc - .5, color="#1A1A1A", lw=0.6)
    ax.set_xticks([(nc - 1) / 2, nc + (len(G) - nc - 1) / 2]); ax.set_xticklabels([f"Control (n = {nc})", f"Injured (n = {len(G) - nc})"], fontsize=6)
    ax.set_ylim(0, 1); ax.set_xlim(-.6, len(G) - .4); ax.set_ylabel("Fraction of\nannotated cells", fontsize=6); ax.set_yticks([0, .5, 1]); ax.tick_params(labelsize=6, length=1.5)
    ax.set_title(title.split(" (")[0], fontsize=6, pad=2); ax.tick_params(axis="x", length=0)
    if k == 0: label(ax, "f", dx=-0.32, dy=1.14)
    G2 = G.copy(); G2.index.name = "unit"; data["f_" + S] = G2.reset_index().assign(injured=lambda d: d.unit.map(units))
    QA[S] = {"animals_ctrl": nc, "animals_inj": len(G) - nc}
handles = [plt.Rectangle((0, 0), 1, 1, fc=ctg_color(g)) for g in CTG_ORDER]
fig.legend(handles, [CTGN[g] for g in CTG_ORDER], loc="upper center", bbox_to_anchor=(0.80, 0.478), ncol=2, fontsize=5, frameon=False, handlelength=1, columnspacing=0.8)
save(fig, "Fig1", data); print(QA)
