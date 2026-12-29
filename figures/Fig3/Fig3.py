#!/usr/bin/env python3
"""Figure 3. Microglial homeostatic scores within approximately comparable reactivity strata: lower in ischemia, inconclusive in TBI.
Representative TBI dataset GSE269748 (Jha laboratory; CCI 24 h; primary-test animals 12 injured v 10 control), panels a-f:
a,b  microglia-only UMAP (visualization only; stratified subsample of the clean microglia; same embedding in a-d), control and
     injured cells highlighted;
c,d  per-cell homeostatic (H) and reactive (R = mean of the standardized DAM/lipid and NF-kB/cytokine scores; R itself is not
     rescaled to unit SD) program scores on the same embedding (background-relative, depth-residualized; the analysis scores);
e    joint distribution of H and R (all clean microglia; contours enclose 25/50/75% of cells per condition; descriptive) with the
     reactive strata used in the decomposition (control percentiles 20/40/60/80/95, dashed);
f    per-animal mean H within each reactive stratum (each dot one animal; strata with >= 10 cells per animal; canonical
     results/discovery_s4/cellstate/cellstate_animals.tsv.gz, recomputed and checked here);
g    per-laboratory within-stratum component (filled) and composition component (open) of the H-score shift (95% CI; animal-level);
h    schematic of the two components, not data: circle counts (cell proportion), fill levels (relative H score) and the three R-score
     strata are illustrative (the analysis uses six); no source data file (D100).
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
# mm: HT height; T1,H1 row a-d; NOTE; T2,H2 row e-f; TG,HG,WG panel g; h: X0,Y0,WW,HH box, TT title, TOPS rows, SX,SW,SH strata, RR radius, PX,PY pitch, WY wedge, RY,KY captions
Y = dict(HT=156, T1=6.2, H1=31, NOTE=41.5, T2=48.5, H2=33, TG=100.6, HG=46, WG=62, DY1=1.082, DYG=1.109, DXG=-0.431, X0=98.5, Y0=91.2, WW=71, HH=64, LY=94.2, TT=97.6, TX=152.3,
                     TOPS=(100.6, 112.6, 124.6), SX=137, SW=9.8, SH=9.8, RR=1.25, PX=3.0, PY=3.3, WY=137.7, RY=140.3, KY=145.6)
HT = Y["HT"]
def A_(x, top, w, h): return [x / 170, 1 - (top + h) / HT, w / 170, h / HT]   # mm from the top left corner
fig = plt.figure(figsize=(W2, HT * MM))
# ---- a-d UMAPs
xy = U[["x", "y"]].values; rng = np.random.default_rng(0); perm = rng.permutation(len(U))
pos = [A_(x, Y["T1"], 37.4, Y["H1"]) for x in (3.4, 44.2, 88.4, 129.2)]
for k, inj in enumerate([False, True]):
    ax = fig.add_axes(pos[k]); label(ax, "ab"[k], dx=0.0, dy=Y["DY1"])
    ax.scatter(xy[:, 0], xy[:, 1], s=0.2, c="#F0F0F0", lw=0, rasterized=True)
    w = (U.injured == inj).values; ax.scatter(xy[w, 0], xy[w, 1], s=0.2, c=INJ if inj else c("neutral"), lw=0, rasterized=True)
    na = U.loc[w, "unit"].nunique(); ax.set_title(f"{'Injured' if inj else 'Control'} ({na} animals, {w.sum():,} cells)", fontsize=7, pad=2)
    umap_ax(ax, xy if k == 0 else None)
for k, (col, nm) in enumerate([("H", "Homeostatic score (H score)"), ("R", "Reactive score (R score)")]):
    ax = fig.add_axes(pos[2 + k]); label(ax, "cd"[k], dx=0.0, dy=Y["DY1"])
    v = U[col].values; o = np.argsort(np.abs(v))
    sc = ax.scatter(xy[o, 0], xy[o, 1], s=0.2, c=v[o], cmap="RdBu_r", vmin=-3, vmax=3, lw=0, rasterized=True)
    ax.set_title(nm, fontsize=7, pad=2); umap_ax(ax)
    cax = ax.inset_axes([0.80, 0.04, 0.03, 0.30]); cb = fig.colorbar(sc, cax=cax, ticks=[-3, 0, 3]); cb.ax.tick_params(labelsize=7, length=1.5)
    cb.set_label("SD", fontsize=7, labelpad=1)
fig.text(0.98, 1 - Y["NOTE"] / HT, f"{len(U):,} of {len(C):,} microglia shown (per-animal subsample)", fontsize=7, ha="right", color="#555555")
# ---- e joint density
ax = fig.add_axes(A_(13.6, Y["T2"], 54.4, Y["H2"])); label(ax, "e", dx=-0.17, dy=1.04)
xr, yr = (-2.5, 4.5), (-5.0, 3.0); bins = 120
for inj, col in [(False, CTL), (True, INJ)]:
    d = C[C.injured == inj]; Hh, xe, ye = np.histogram2d(d.R, d.H, bins=bins, range=[xr, yr]); Hh = gaussian_filter(Hh, 2.0); Hh /= Hh.sum()
    srt = np.sort(Hh.ravel())[::-1]; cs = np.cumsum(srt); lev = sorted({srt[np.searchsorted(cs, q)] for q in (0.75, 0.5, 0.25)})
    ax.contour((xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2, Hh.T, levels=lev, colors=[col], linewidths=[0.6, 0.9, 1.2])
    ax.plot(d.R.median(), d.H.median(), "+", color=col, ms=6, mew=1.2)
for ct in cuts: ax.axvline(ct, color="#777777", lw=0.5, ls="--")
zero(ax, "y"); ax.set_xlim(*xr); ax.set_ylim(*yr); ax.set_yticks(range(-5, 4)); ax.set_xlabel("R score (mean of two standardized scores)"); ax.set_ylabel("H score (control-cell SD)")
ax.plot([], [], color=CTL, label="Control cells"); ax.plot([], [], color=INJ, label="Injured cells"); ax.legend(frameon=False, fontsize=7, loc="upper right", bbox_to_anchor=(1.02, 0.93), handlelength=1.2, borderaxespad=0.1)
ax.text(np.mean([cuts[0], xr[0]]), yr[1] - 0.25, "<20", fontsize=7, ha="center", va="top", color="#555555"); ax.text(np.mean([cuts[-1], xr[1]]), yr[1] - 0.25, ">95", fontsize=7, ha="center", va="top", color="#555555")
ax.set_title("Jha (CCI 24 h): all clean microglia", fontsize=7, pad=2)
# ---- f per-animal within-stratum H
ax = fig.add_axes(A_(88.4, Y["T2"], 78.2, Y["H2"])); label(ax, "f", dx=-0.11, dy=1.04)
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
zero(ax, "y"); ax.set_xticks(range(6)); ax.set_xticklabels(SN, fontsize=7); ax.set_xlabel("R-score stratum (control-cell percentile)")
ax.set_ylabel("Mean H score per animal\n(control-cell SD)"); ax.set_xlim(-0.5, 5.5)
ax.scatter([], [], s=7, color=CTL, label="Control animals (10)"); ax.scatter([], [], s=7, color=INJ, label="Injured animals (12)"); ax.plot([], [], color="#1A1A1A", lw=0.9, label="Mean")
ax.set_ylim(-3.3, 1.05); ax.set_yticks(np.arange(-3, 1.1, 0.5)); ax.legend(frameon=False, fontsize=7, loc="upper center", ncol=3, borderaxespad=0.2, handlelength=1.2, handletextpad=0.3, columnspacing=1.0)
ax.set_title("Jha: H score within comparable R-score strata", fontsize=7, pad=2)
# ---- g (all laboratories)
L = pd.read_csv(S4D / "cs_lab_effects_with_validation.tsv", sep="\t"); L = L[L.variant == "primary"]
order = ["Jha_Pitt", "Dietrich_Miami", "Yang_UCLA", "Ji_Petretto", "Hao", "Lv", "ZhangW", "LiP", "Dong", "Ninkovic"]
catof = {"Jha_Pitt": "TBI", "Dietrich_Miami": "TBI", "Yang_UCLA": "TBI", "Ji_Petretto": "TBI", "Hao": "Ischaemia", "Lv": "Ischaemia", "ZhangW": "Ischaemia", "LiP": "Ischaemia", "Dong": "Ischaemia", "Ninkovic": "StabWound"}
sn = {"Ji_Petretto", "Dong"}
ax = fig.add_axes(A_(30, Y["TG"], Y["WG"], Y["HG"])); label(ax, "g", dx=Y["DXG"], dy=Y["DYG"]); axg = ax
y = np.arange(len(order))[::-1]; A = []
for yi, lab in zip(y, order):
    for q, off, fill in [("within", 0.15, True), ("composition", -0.15, False)]:
        r = L[(L.lab == lab) & (L.quantity == q)].iloc[0]; A.append(dict(lab=lab, quantity=q, est=r.est, lo=r.lo, hi=r.hi, n_inj=r.n_inj, n_ctl=r.n_ctl))
        col = c(catof[lab]); ci(ax, r.est, yi + off, r.lo, r.hi, col, mfc=col if fill else "white")
zero(ax); ax.set_yticks(y); ax.set_yticklabels([f"{LABN[l]} ({int(L[(L.lab == l)].n_inj.iloc[0])} v {int(L[(L.lab == l)].n_ctl.iloc[0])})" for l in order], fontsize=7)
ax.set_xlabel("H-score shift, injured − control (control-cell SD, 95% CI)"); ax.set_ylim(-0.6, 9.6)
from matplotlib.lines import Line2D
K = lambda m, f, e, l: Line2D([], [], ls="", marker=m, mfc=f, mec=e, ms=3, label=l)
key = ax.legend(handles=[K("o", "#555555", "#555555", "Within-stratum component"), K("o", "white", "#555555", "Composition component")], frameon=False, fontsize=7, loc="lower center",
                bbox_to_anchor=(0.42, 0.99), ncol=2, borderaxespad=0.1, handletextpad=0.1, columnspacing=0.8); ax.add_artist(key)
ax.legend(handles=[K("s", c(k), c(k), CATN[k]) for k in ("TBI", "Ischaemia", "StabWound")], frameon=False, fontsize=7, loc="lower left", bbox_to_anchor=(0.0, 0.0), borderaxespad=0.1, handletextpad=0.1, labelspacing=0.25)
ax.set_title("Decomposition of the H-score shift, all laboratories", fontsize=7, pad=12, x=0.40)
# ---- h schematic (illustrative cell numbers and fill levels; no data)
from matplotlib.patches import Circle, Rectangle, Polygon
X0, Y0, WW, HH = (Y[k_] for k_ in ("X0", "Y0", "WW", "HH")); ax = fig.add_axes(A_(X0, Y0, WW, HH)); ax.set_xlim(X0, X0 + WW); ax.set_ylim(Y0 + HH, Y0); ax.axis("off")
ax.text(X0, Y["LY"], "h", fontsize=9, fontweight="bold", ha="left", va="center"); ax.text(Y["TX"], Y["TT"], "Schematic, not data", fontsize=8, fontweight="bold", ha="center", va="center")
SX, SW, SH, RR, FILL = Y["SX"], Y["SW"], Y["SH"], Y["RR"], "#2F6F73"
def glyph(x, y, lev):
    a = np.arcsin(2 * lev - 1); th = np.linspace(np.pi - a, 2 * np.pi + a, 60)   # chord at height lev; y axis points down
    ax.add_patch(Circle((x, y), RR, fc="white", ec="none", zorder=3)); ax.add_patch(Polygon(np.c_[x + RR * np.cos(th), y - RR * np.sin(th)], fc=FILL, ec="none", zorder=4)); ax.add_patch(Circle((x, y), RR, fc="none", ec="#1A1A1A", lw=0.6, zorder=5))
base_ = (.80, .76, .56); low_ = tuple(v - .34 for v in base_)
for top, n_, lv, nm, sub, mk in ((Y["TOPS"][0], (6, 4, 2), base_, "Control", "", None), (Y["TOPS"][1], (2, 4, 6), base_, "Composition component", "cell proportions differ", "white"), (Y["TOPS"][2], (6, 4, 2), low_, "Within-stratum component", "relative H scores differ", "#555555")):
    yt = top + SH / 2 - (1.9 if sub else 0)
    if mk: ax.plot(X0 + 2.2, yt, "o", ms=3, mfc=mk, mec="#555555", clip_on=False)
    ax.text(X0 + 4, yt, nm, fontsize=7, fontweight="bold", ha="left", va="center"); ax.text(X0 + 4, yt + 1.9, sub, fontsize=7, ha="left", va="top", linespacing=1.15)
    for k in range(3):
        ax.add_patch(Rectangle((SX + k * (SW + .6), top), SW, SH, fc=("#F6EFE2", "#E6CC9B", "#C99A4E")[k], ec="none")); m = SX + k * (SW + .6) + SW / 2
        nr = [3] * (n_[k] // 3) + ([n_[k] % 3] if n_[k] % 3 else []) if n_[k] != 4 else [2, 2]
        for ri, q in enumerate(nr):
            for ci_ in range(q): glyph(m + (ci_ - (q - 1) / 2) * Y["PX"], top + SH / 2 + (ri - (len(nr) - 1) / 2) * Y["PY"], lv[k])
RX = SX + 3 * SW + 1.2
ax.add_patch(Polygon([(SX, Y["WY"]), (RX, Y["WY"]), (RX, Y["WY"] - 1.8)], fc="#5B6068", ec="none")); ax.text((SX + RX) / 2, Y["RY"], "R-score stratum (low to high)", fontsize=7, ha="center", va="center")
KX = X0 + 24.5
for q in (-1, 0, 1): ax.add_patch(Circle((KX + q * 2.7, Y["KY"]), RR, fc="white", ec="#1A1A1A", lw=0.6))
ax.text(KX + 5.2, Y["KY"], "Circles per stratum: Cell proportion", fontsize=7, ha="left", va="center")
glyph(KX + 2.7, Y["KY"] + 4.3, .55); ax.text(KX + 5.2, Y["KY"] + 4.3, "Fill level: Relative H score", fontsize=7, ha="left", va="center")
data = {"ad": U.reset_index().rename(columns={"index": "cell"}), "e": C.reset_index().rename(columns={"index": "cell"})[["cell", "unit", "injured", "H", "R", "stratum"]],   # all cells behind the contours
        "f": pd.DataFrame(F), "g": pd.DataFrame(A)}
# ---- check: panel g markers and intervals read back from the axes equal the source values; none clipped
G_ = pd.DataFrame(A); got = [(h.lines[0].get_xdata()[0], *h.lines[2][0].get_segments()[0][:, 0]) for h in axg.containers]
assert len(got) == 20 and np.allclose(np.array(got), G_[["est", "lo", "hi"]].values); x0_, x1_ = axg.get_xlim(); assert x0_ < G_.lo.min() and x1_ > G_.hi.max()
save(fig, "Fig3", data); print("QA ok: exported cells reproduce canonical animal table and within-stratum animal means; panel g: 20 estimates and intervals match")
