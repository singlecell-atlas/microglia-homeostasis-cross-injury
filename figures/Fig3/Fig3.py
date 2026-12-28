#!/usr/bin/env python3
"""Figure 3. Microglial cell-state architecture: homeostatic transcripts decline within comparable reactive states (mouse).
Representative TBI dataset GSE269748 (Jha laboratory; CCI 24 h; primary-test animals 12 injured v 10 control), panels a-f:
a,b  microglia-only UMAP (visualization only; stratified subsample of the clean microglia; same embedding in a-d), control and
     injured cells highlighted;
c,d  per-cell homeostatic (H) and reactive (R = mean of the standardized DAM/lipid and NF-kB/cytokine scores; R itself is not
     rescaled to unit SD) program scores on the same embedding (background-relative, depth-residualized; the analysis scores);
e    joint distribution of H and R (all clean microglia; contours enclose 25/50/75% of cells per condition; descriptive) with the
     reactive strata used in the decomposition (control percentiles 20/40/60/80/95, dashed);
f    per-animal mean H within each reactive stratum (each dot one animal; strata with >= 10 cells per animal; canonical
     results/discovery_s4/cellstate/cellstate_animals.tsv.gz, recomputed and checked here);
g    per-laboratory decomposition of the H-score shift into within-stratum and composition parts (95% CI; animal-level).
The former panel h (H-score shift within each stratum, per laboratory) moved to Figure S2h (D88).
Inference rests on animals (f-g); UMAP geometry and cell counts (a-e) are descriptive."""
import os  # GLIA_* path variables (publication export)
import sys, importlib.util; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
from scipy.ndimage import gaussian_filter
start()
S, LAB = "GSE269748", "Jha_Pitt"
U = pd.read_csv(VIZ / S / "microglia_umap.tsv.gz", sep="\t", index_col=0)
C = pd.read_csv(VIZ / S / "microglia_cells.tsv.gz", sep="\t", index_col=0)
CA = pd.read_csv(S4 / "cellstate/cellstate_animals.tsv.gz", sep="\t"); CA = CA[(CA.lab == LAB) & (CA.celltype == "Microglia") & (CA.variant == "primary")]
# QA: exported cells reproduce the canonical animal table
chk = C.groupby("unit").agg(n=("H", "size"), Hbar=("H", "mean")).join(CA.set_index("unit")[["n", "Hbar"]], rsuffix="_can")
assert (chk.n == chk.n_can).all() and np.allclose(chk.Hbar, chk.Hbar_can, atol=1e-3), chk
import json; cuts = json.loads((VIZ / S / "log.json").read_text())["R_cuts"]
CTL, INJ = c("control"), c("TBI")
fig = plt.figure(figsize=(W2, 200 * MM))
# ---- a-d UMAPs
xy = U[["x", "y"]].values; rng = np.random.default_rng(0); perm = rng.permutation(len(U))
pos = [[0.02, 0.74, 0.22, 0.21], [0.26, 0.74, 0.22, 0.21], [0.52, 0.74, 0.22, 0.21], [0.76, 0.74, 0.22, 0.21]]
for k, inj in enumerate([False, True]):
    ax = fig.add_axes(pos[k]); label(ax, "ab"[k], dx=0.0, dy=1.13)
    ax.scatter(xy[:, 0], xy[:, 1], s=0.2, c="#F0F0F0", lw=0, rasterized=True)
    w = (U.injured == inj).values; ax.scatter(xy[w, 0], xy[w, 1], s=0.2, c=INJ if inj else c("neutral"), lw=0, rasterized=True)
    na = U.loc[w, "unit"].nunique(); ax.set_title(f"{'Injured' if inj else 'Control'} ({na} animals, {w.sum():,} cells)", fontsize=7, pad=2)
    umap_ax(ax, xy if k == 0 else None)
for k, (col, nm) in enumerate([("H", "Homeostatic score (H score)"), ("R", "Reactive score (R score)")]):
    ax = fig.add_axes(pos[2 + k]); label(ax, "cd"[k], dx=0.0, dy=1.13)
    v = U[col].values; o = np.argsort(np.abs(v))
    sc = ax.scatter(xy[o, 0], xy[o, 1], s=0.2, c=v[o], cmap="RdBu_r", vmin=-3, vmax=3, lw=0, rasterized=True)
    ax.set_title(nm, fontsize=7, pad=2); umap_ax(ax)
    cax = ax.inset_axes([0.80, 0.04, 0.03, 0.30]); cb = fig.colorbar(sc, cax=cax, ticks=[-3, 0, 3]); cb.ax.tick_params(labelsize=7, length=1.5)
    cb.set_label("SD", fontsize=7, labelpad=1)
fig.text(0.98, 0.728, f"{len(U):,} of {len(C):,} microglia shown (per-animal subsample)", fontsize=7, ha="right", color="#555555")
# ---- e joint density
ax = fig.add_axes([0.08, 0.43, 0.32, 0.26]); label(ax, "e", dx=-0.17, dy=1.04)
xr, yr = (-2.5, 4.5), (-5.0, 3.0); bins = 120
for inj, col in [(False, CTL), (True, INJ)]:
    d = C[C.injured == inj]; Hh, xe, ye = np.histogram2d(d.R, d.H, bins=bins, range=[xr, yr]); Hh = gaussian_filter(Hh, 2.0); Hh /= Hh.sum()
    srt = np.sort(Hh.ravel())[::-1]; cs = np.cumsum(srt); lev = sorted({srt[np.searchsorted(cs, q)] for q in (0.75, 0.5, 0.25)})
    ax.contour((xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2, Hh.T, levels=lev, colors=[col], linewidths=[0.6, 0.9, 1.2])
    ax.plot(d.R.median(), d.H.median(), "+", color=col, ms=6, mew=1.2)
for ct in cuts: ax.axvline(ct, color="#777777", lw=0.5, ls="--")
zero(ax, "y"); ax.set_xlim(*xr); ax.set_ylim(*yr); ax.set_xlabel("R score (mean of two standardized scores)"); ax.set_ylabel("H score (control-cell SD)")
ax.plot([], [], color=CTL, label="Control cells"); ax.plot([], [], color=INJ, label="Injured cells"); ax.legend(frameon=False, fontsize=7, loc="upper right", bbox_to_anchor=(1.0, 0.92))
ax.text(np.mean([cuts[0], xr[0]]), yr[1] - 0.25, "<20", fontsize=7, ha="center", va="top", color="#555555"); ax.text(np.mean([cuts[-1], xr[1]]), yr[1] - 0.25, ">95", fontsize=7, ha="center", va="top", color="#555555")
ax.set_title("Jha (CCI 24 h): all clean microglia", fontsize=7, pad=2)
# ---- f per-animal within-stratum H
ax = fig.add_axes([0.52, 0.43, 0.46, 0.26]); label(ax, "f", dx=-0.11, dy=1.04)
F = []
SN = ["<20", "20–40", "40–60", "60–80", "80–95", ">95"]
for k in range(6):
    for inj, col, off in [(False, CTL, -0.17), (True, INJ, 0.17)]:
        d = CA[CA.injured == inj]; v = d[f"m{k}"].dropna()
        # recompute: animal mean H in stratum k (>= 10 cells) from exported cells
        rc = C[(C.injured == inj) & (C.stratum == k)].groupby("unit").H.agg(["mean", "size"]); rc = rc[rc["size"] >= 10]["mean"]
        assert np.allclose(np.sort(rc.values), np.sort(v.values), atol=1e-3), (k, inj)
        jit = np.random.default_rng(k).uniform(-0.07, 0.07, len(v))
        ax.scatter(k + off + jit, v, s=7, color=col, lw=0.3, edgecolors="white", zorder=3)
        ax.plot([k + off - 0.12, k + off + 0.12], [v.mean()] * 2, color="#1A1A1A", lw=0.9, zorder=4)
        for u, val in v.items(): F.append(dict(stratum=SN[k], injured=inj, unit=d.loc[u, "unit"], mean_H=val))
zero(ax, "y"); ax.set_xticks(range(6)); ax.set_xticklabels(SN, fontsize=7); ax.set_xlabel("Reactive stratum (control-cell percentile of R score)")
ax.set_ylabel("Mean H score per animal\n(control-cell SD)"); ax.set_xlim(-0.5, 5.5)
ax.scatter([], [], s=7, color=CTL, label="Control animals (10)"); ax.scatter([], [], s=7, color=INJ, label="Injured animals (12)"); ax.plot([], [], color="#1A1A1A", lw=0.9, label="Mean")
ax.set_ylim(-3.3, 1.05); ax.legend(frameon=False, fontsize=7, loc="upper center", ncol=3, borderaxespad=0.2, handlelength=1.2, handletextpad=0.3, columnspacing=1.0)
ax.set_title("Jha: H score within comparable reactive states", fontsize=7, pad=2)
# ---- g, h (all laboratories)
L = pd.read_csv(S4D / "cs_lab_effects_with_validation.tsv", sep="\t"); L = L[L.variant == "primary"]
order = ["Jha_Pitt", "Dietrich_Miami", "Yang_UCLA", "Ji_Petretto", "Hao", "Lv", "ZhangW", "LiP", "Dong", "Ninkovic"]
catof = {"Jha_Pitt": "TBI", "Dietrich_Miami": "TBI", "Yang_UCLA": "TBI", "Ji_Petretto": "TBI", "Hao": "Ischaemia", "Lv": "Ischaemia", "ZhangW": "Ischaemia", "LiP": "Ischaemia", "Dong": "Ischaemia", "Ninkovic": "StabWound"}
sn = {"Ji_Petretto", "Dong"}
ax = fig.add_axes([0.20, 0.06, 0.44, 0.29]); label(ax, "g", dx=-0.28, dy=1.04)
y = np.arange(len(order))[::-1]; A = []
for yi, lab in zip(y, order):
    for q, off, fill in [("within", 0.15, True), ("composition", -0.15, False)]:
        r = L[(L.lab == lab) & (L.quantity == q)].iloc[0]; A.append(dict(lab=lab, quantity=q, est=r.est, lo=r.lo, hi=r.hi, n_inj=r.n_inj, n_ctl=r.n_ctl))
        col = c(catof[lab]); ci(ax, r.est, yi + off, r.lo, r.hi, col, mfc=col if fill else "white")
zero(ax); ax.set_yticks(y); ax.set_yticklabels([f"{LABN[l]} ({int(L[(L.lab == l)].n_inj.iloc[0])} v {int(L[(L.lab == l)].n_ctl.iloc[0])})" for l in order], fontsize=7)
ax.set_xlabel("H-score shift, injured − control (control-cell SD, 95% CI)"); ax.plot([], [], "o", color="#555555", label="Within-stratum component"); ax.plot([], [], "o", mfc="white", color="#555555", label="Composition component")
for cat_ in ["TBI", "Ischaemia", "StabWound"]: ax.plot([], [], "s", color=c(cat_), ms=3, label=CATN[cat_])
ax.legend(frameon=False, fontsize=7, loc="center left", bbox_to_anchor=(1.03, 0.5), ncol=1)
ax.set_title("Decomposition of the H-score shift, all laboratories", fontsize=7, pad=2)
data = {"ad": U.reset_index().rename(columns={"index": "cell"}), "e": C.reset_index().rename(columns={"index": "cell"})[["cell", "unit", "injured", "H", "R", "stratum"]],   # all cells behind the contours
        "f": pd.DataFrame(F), "g": pd.DataFrame(A)}
save(fig, "Fig3", data); print("QA ok: exported cells reproduce canonical animal table and within-stratum animal means")
