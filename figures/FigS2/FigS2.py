#!/usr/bin/env python3
"""Supplementary Figure 2. Microglial cell-state structure in the representative ischemia dataset and in every laboratory (mouse).
a-c  GSE174574 (Hao laboratory; tMCAO 24 h; 3 v 3): microglia-only UMAP (visualization only; all clean microglia) with
     control/injured cells (a) and the per-cell homeostatic (b) and reactive (c) program scores used in the analysis;
d    Hao: per-animal mean H within each reactive stratum (cellstate/cellstate_animals.tsv.gz);
e    joint distribution of H and R per laboratory (clean microglia of the primary-test animals; contours enclose 50% of cells per
     condition; dashed lines: the laboratory's control-cell R percentiles 20 and 95; descriptive; Zhang W units are pools of ten
     mice; scores from
     results/discovery_s4/cellstate/cells/, units and axes from cellstate/02_cellstate.py);
f    fraction of microglia below the control median of H (mean over animals), injured vs control
     (stage4d/cs_population_vs_universal.tsv);
g    category means (TBI k = 4 discovery laboratories; ischemia k = 5; DerSimonian-Laird with Hartung-Knapp 95% CI) of the
     total, within-stratum and composition H-score shifts and of the H score in the least-reactive 40% (cellstate/cellstate_category_meta.tsv);
h    H-score shift within each reactive stratum per laboratory (stage4d/cs_lab_effects_with_validation.tsv, primary variant;
     moved from main Figure 3h in D88; descriptive comparison of curves, not a test)."""
import os  # GLIA_* path variables (publication export)
import sys, importlib.util, json; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
from scipy.ndimage import gaussian_filter
start()
spec = importlib.util.spec_from_file_location("cs02", P / "analysis/discovery_s4/cellstate/02_cellstate.py"); cs = importlib.util.module_from_spec(spec); spec.loader.exec_module(cs)
CTL = c("control"); HT, B0 = 240.0, 45.0; fig = plt.figure(figsize=(W2, HT * MM))
def AX(x, y, w, h): return fig.add_axes([x, (y * 193 + B0) / HT, w, h * 193 / HT])   # original 205-mm layout shifted up; panel h added below
# ---- a-c Hao
S = "GSE174574"; U = pd.read_csv(VIZ / S / "microglia_umap.tsv.gz", sep="\t", index_col=0); xy = U[["x", "y"]].values
for k in range(3):
    ax = AX(*[0.03 + k * 0.17, 0.79, 0.15, 0.18]); label(ax, "abc"[k], dx=-0.02, dy=1.06)
    if k == 0:
        o = np.random.default_rng(0).permutation(len(U))
        ax.scatter(xy[o, 0], xy[o, 1], s=0.3, c=np.where(U.injured.values[o], c("Ischaemia"), CTL), lw=0, rasterized=True)
        ax.set_title("Hao (tMCAO 24 h): control / injured", fontsize=6, pad=2); umap_ax(ax, xy)
        ax.scatter([], [], s=4, color=CTL, label=f"Control ({(~U.injured).sum():,})"); ax.scatter([], [], s=4, color=c("Ischaemia"), label=f"Injured ({U.injured.sum():,})")
        ax.legend(frameon=False, fontsize=5, loc="upper right", bbox_to_anchor=(1.18, 1.0), handletextpad=0.1)
    else:
        col = "H" if k == 1 else "R"; v = U[col].values; o = np.argsort(np.abs(v))
        sc = ax.scatter(xy[o, 0], xy[o, 1], s=0.3, c=v[o], cmap="RdBu_r", vmin=-3, vmax=3, lw=0, rasterized=True); umap_ax(ax)
        ax.set_title("H score" if k == 1 else "R score", fontsize=6, pad=2)
        cax = ax.inset_axes([0.88, 0.05, 0.035, 0.32]); cb = fig.colorbar(sc, cax=cax, ticks=[-3, 0, 3]); cb.ax.tick_params(labelsize=5, length=1.5)
# ---- d Hao per-animal within-stratum H (canonical animal table)
CA = pd.read_csv(S4 / "cellstate/cellstate_animals.tsv.gz", sep="\t"); CA = CA[(CA.lab == "Hao") & (CA.celltype == "Microglia") & (CA.variant == "primary")]
ax = AX(*[0.62, 0.79, 0.36, 0.17]); label(ax, "d", dx=-0.13, dy=1.10); SN = ["<20", "20–40", "40–60", "60–80", "80–95", ">95"]; Dh = []
for k in range(6):
    for inj, col, off in [(False, CTL, -0.17), (True, c("Ischaemia"), 0.17)]:
        v = CA[CA.injured == inj][f"m{k}"].dropna()
        ax.scatter(k + off + np.linspace(-0.05, 0.05, len(v)), v, s=8, color=col, lw=0.3, edgecolors="white", zorder=3)
        if len(v): ax.plot([k + off - 0.11, k + off + 0.11], [v.mean()] * 2, color="#1A1A1A", lw=0.8)
        for u, val in zip(CA[CA.injured == inj].loc[v.index, "unit"], v): Dh.append(dict(stratum=SN[k], injured=inj, unit=u, mean_H=val))
zero(ax, "y"); ax.set_xticks(range(6)); ax.set_xticklabels(SN, fontsize=5); ax.set_xlabel("Reactive stratum (control percentile of R score)", fontsize=6)
ax.set_ylabel("Mean H score per animal", fontsize=6); ax.tick_params(labelsize=5, length=1.5); ax.set_title("Hao: H score within reactive strata (3 v 3 animals)", fontsize=6, pad=2)
# ---- e per-lab joint distributions
order = ["Jha_Pitt", "Dietrich_Miami", "Yang_UCLA", "Ji_Petretto", "Hao", "Lv", "ZhangW", "LiP", "Dong", "Ninkovic"]
catof = {"Jha_Pitt": "TBI", "Dietrich_Miami": "TBI", "Yang_UCLA": "TBI", "Ji_Petretto": "TBI", "Hao": "Ischaemia", "Lv": "Ischaemia", "ZhangW": "Ischaemia", "LiP": "Ischaemia", "Dong": "Ischaemia", "Ninkovic": "StabWound"}
xr, yr = (-2.5, 5.0), (-5.5, 3.0); D = []; Ecells = []
for i, lab in enumerate(order):
    cat_, Sx, _ = cs.LABS[lab]
    d = pd.read_csv(P / f"results/discovery_s4/cellstate/cells/{Sx}.tsv.gz", sep="\t", index_col=0); d = d[d.celltype == "Microglia"]
    d = cs.units_primary(lab, d)
    if "injured" not in d: d["injured"] = ~d.is_ctrl.astype(bool)
    a = cs.axes(d, "Microglia", "primary"); cuts = np.quantile(a.loc[~a.injured, "R"], cs.QS)
    Ecells.append(a[["unit", "injured", "R", "H"]].assign(lab=lab).reset_index().rename(columns={"index": "cell"}))
    r_, c_ = divmod(i, 5); ax = AX(*[0.07 + c_ * 0.185, 0.555 - r_ * 0.185, 0.155, 0.15])
    if i == 0: label(ax, "e", dx=-0.36, dy=1.18)
    for inj, col in [(False, CTL), (True, c(catof[lab]))]:
        s = a[a.injured == inj]; Hh, xe, ye = np.histogram2d(s.R, s.H, bins=90, range=[xr, yr]); Hh = gaussian_filter(Hh, 2.0); Hh /= Hh.sum()
        srt = np.sort(Hh.ravel())[::-1]; lev = srt[np.searchsorted(np.cumsum(srt), 0.5)]
        ax.contour((xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2, Hh.T, levels=[lev], colors=[col], linewidths=0.9)
        ax.plot(s.R.median(), s.H.median(), "+", color=col, ms=4, mew=0.9)
        D.append(dict(lab=lab, injured=inj, animals=s.unit.nunique(), cells=len(s), median_R=s.R.median(), median_H=s.H.median()))
    for ct in (cuts[0], cuts[-1]): ax.axvline(ct, color="#999999", lw=0.4, ls="--")
    zero(ax, "y"); ax.set_xlim(*xr); ax.set_ylim(*yr); ax.tick_params(labelsize=5, length=1.5)
    na = a.groupby("injured").unit.nunique(); ax.set_title(f"{LABN[lab]} ({na.get(True, 0)} v {na.get(False, 0)})", fontsize=6, pad=1.5)
    if c_ == 0: ax.set_ylabel("H score", fontsize=6)
    else: ax.set_yticklabels([])
    if r_ == 1: ax.set_xlabel("R score", fontsize=6)
    else: ax.set_xticklabels([])
# ---- f fraction below control median
U2 = pd.read_csv(S4D / "cs_population_vs_universal.tsv", sep="\t"); ordc = order + ["Hsieh_UCSF", "Newell_Iowa"]; U2 = U2.set_index("lab").loc[ordc].reset_index()
catof.update({"Hsieh_UCSF": "HeldOut", "Newell_Iowa": "HeldOut"})
ax = AX(*[0.09, 0.085, 0.38, 0.19]); label(ax, "f", dx=-0.17, dy=1.12)
x = np.arange(len(U2)); ax.bar(x, U2.inj_below_ctrl_median, color=[c(catof[l]) for l in U2.lab], width=0.7)
ax.scatter(x, U2.ctl_below_ctrl_median, marker="_", s=40, color="#333333", zorder=3, label="Control animals")
ax.axhline(0.5, color="#BBBBBB", lw=0.5, zorder=0); ax.set_ylim(0, 1.05); ax.set_xticks(x); ax.set_xticklabels([LABN[l] for l in U2.lab], rotation=45, ha="right", fontsize=6)
ax.set_ylabel("Fraction of injured microglia\nbelow control median H score")
for cat_ in ["TBI", "Ischaemia", "StabWound", "TBI_val"]: ax.bar([0], [0], color=c(CATC[cat_]), label=CATN[cat_])
ax.legend(frameon=False, fontsize=5, loc="lower left", bbox_to_anchor=(0.0, 1.0), borderaxespad=0, ncol=5, handlelength=1, columnspacing=0.8)
# ---- g category means
CM = pd.read_csv(S4 / "cellstate/cellstate_category_meta.tsv", sep="\t"); CM = CM[(CM.celltype == "Microglia") & (CM.variant == "primary")]
qs = [("total", "Total H-score shift"), ("within", "Within-stratum"), ("composition", "Composition"), ("lowR_H", "Least-reactive 40%")]
ax = AX(*[0.70, 0.085, 0.27, 0.19]); label(ax, "g", dx=-0.45, dy=1.12); Fd = []
for i, (q, ql) in enumerate(qs):
    for cat, off in [("TBI", 0.15), ("Ischaemia", -0.15)]:
        r = CM[(CM.quantity == q) & (CM.cat == cat)].iloc[0]; Fd.append(dict(quantity=q, cat=cat, mean=r["mean"], lo=r.lo, hi=r.hi, k=r.k, n_same_sign=r.n_same_sign))
        ci(ax, r["mean"], len(qs) - 1 - i + off, r.lo, r.hi, c(cat))
zero(ax); ax.set_yticks(range(len(qs))[::-1]); ax.set_yticklabels([q[1] for q in qs], fontsize=6); ax.set_xlabel("Category mean (control-cell SD, 95% CI)")
ax.plot([], [], "o", color=c("TBI"), label="TBI (4 labs)"); ax.plot([], [], "o", color=c("Ischaemia"), label="Ischemia (5 labs)")
ax.legend(frameon=False, fontsize=6, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, borderaxespad=0)
# ---- h H-score shift within each reactive stratum, per laboratory (moved from main Figure 3h; D88)
L = pd.read_csv(S4D / "cs_lab_effects_with_validation.tsv", sep="\t"); L = L[L.variant == "primary"]; sn = {"Ji_Petretto", "Dong"}
ax = fig.add_axes([0.09, 0.042, 0.50, 0.128]); label(ax, "h", dx=-0.10, dy=1.04); Hh_ = []
for lab in order:
    v = [L[(L.lab == lab) & (L.quantity == f"stratum{k}_H")].est.iloc[0] for k in range(6)]; Hh_.append(dict(lab=lab, **{f"stratum{k}": v[k] for k in range(6)}))
    ax.plot(range(6), v, marker="o", color=c(catof[lab]), lw=0.8, ms=2.5, ls="--" if lab in sn else "-", alpha=0.9)
ends = sorted([(L[(L.lab == l) & (L.quantity == "stratum5_H")].est.iloc[0], l) for l in order]); ypos = []
for v_, l in ends:
    yv = v_ if not ypos else max(v_, ypos[-1] + 0.36); ypos.append(yv); ax.text(5.15, yv, LABN[l], fontsize=5, va="center", color="#1A1A1A")
zero(ax, "y"); ax.set_xticks(range(6)); ax.set_xticklabels(SN, fontsize=6); ax.set_xlim(-0.3, 6.3)
ax.set_xlabel("Reactive stratum (control-cell percentile of R score)"); ax.set_ylabel("H-score shift\nwithin stratum (SD)")
ax.plot([], [], "-", color="#555555", label="scRNA-seq"); ax.plot([], [], "--", color="#555555", label="snRNA-seq")
for cat_ in ["TBI", "Ischaemia", "StabWound"]: ax.plot([], [], "-", color=c(cat_), label=CATN[cat_])
ax.legend(frameon=False, fontsize=6, loc="center left", bbox_to_anchor=(1.17, 0.5))
save(fig, "FigS2", {"ac": U.reset_index().rename(columns={"index": "cell"}), "d": pd.DataFrame(Dh), "e": pd.DataFrame(D), "e_cells": pd.concat(Ecells), "f": U2, "g": pd.DataFrame(Fd), "h": pd.DataFrame(Hh_)})
