#!/usr/bin/env python3
"""Figure 5. Temporal course and spatial organization of the glial injury response (mouse).
a  microglial program effects over time after closed-skull CCI (GSE271769; 4 v 4 per time; 95% CI) with the 8-month sorted-
   microglia estimate from a different laboratory (GSE283556, 12 v 12; whole-brain sort); temporal/temporal_readings.tsv,
   stage4d/bulk_rna_programmes.tsv;
b,c  deposited H&E images (GSE313407 Visium; orientation as deposited) of the pre-selected CCI 2 d section (GSM9367525; the
   only section with a 'clear' H&E landmark in the primary 2 d set) and a sham section of the same experiment, day and image
   scale (GSM9367528). Triangle: lesion landmark set on the H&E image before any expression file was read (single rater);
   dashed circles: 0.5 and 1.5 mm from the landmark (distance bands of panel i);
d,e  microglial homeostatic program on the CCI (d) and sham (e) sections (common scale, clipped at +/-4 sham-spot SD);
f,g  DAM/lipid (f) and astrocyte pan-reactive (g) programs on the CCI section (common scale, clipped at +/-12); program scores are
   background-relative, residualized on log UMI and standardized to sham spots; spatial/GSE313407_exp1_spots.tsv.gz. The NNLS
   abundance estimate is not shown because the deconvolution failed validation;
h  distance profiles at 2 d after CCI, injured - sham per distance band (two animal sets sharing the sham group; 95% CI;
   spatial/spatial_readings.tsv). Spot-level values combine cell abundance and per-cell expression and are not cell-specific; at spot
   level the microglial homeostatic program is not reduced near the lesion (d, h), so abundance and per-cell expression are not
   separable in these data."""
import os  # GLIA_* path variables (publication export)
import sys, json; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
from matplotlib.collections import EllipseCollection
from PIL import Image
start()
SCALE_Y = 0.80  # layout only: retain >=7 pt text while reserving height for the figure legend
FH = 212 * SCALE_Y
fig = plt.figure(figsize=(W2, FH * MM)); FW = W2 / MM
def axmm(x, top, w, h): return fig.add_axes([x / FW, 1 - (top + h) * SCALE_Y / FH, w / FW, h * SCALE_Y / FH])
def lab(ax, l, x, y):  # panel letter with its right edge at x mm and its baseline at y mm from the top
    ax.apply_aspect(); b = ax.get_position(); return label(ax, l, dx=(x / FW - b.x0) / b.width, dy=((1 - y * SCALE_Y / FH) - b.y0) / b.height)
progs = ["homeo_microglia", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "dam_lipid"]
# ---- a temporal
T = pd.read_csv(S4 / "temporal/temporal_readings.tsv", sep="\t"); T = T[(T.study == "GSE271769") & (T.celltype == "Microglia")]
B = pd.read_csv(S4D / "bulk_rna_programmes.tsv", sep="\t"); B = B[B.dataset == "GSE283556_microglia_8mo_CCI"]
ax = axmm(17, 7, 58, 46); lab(ax, "a", 4, 5)
X = {"1d": 0, "7d": 1, "28d": 2}; A = []
for k, p in enumerate(progs):
    r = T[T.programme == p].iloc[0]; off = (k - 2) * 0.07
    xs = [X[t] + off for t in X]; e = [r[f"eff_{t}"] for t in X]; lo = [r[f"lo_{t}"] for t in X]; hi = [r[f"hi_{t}"] for t in X]
    ax.errorbar(xs, e, yerr=[np.subtract(e, lo), np.subtract(hi, e)], fmt="-o", color=c(p), ms=2.8, lw=0.9, elinewidth=0.6, capsize=0, label=PL[p])
    b = B[B.programme == p].iloc[0]; ci(ax, 3.3 + off, b.est, b.lo, b.hi, c(p), marker="s", horizontal=False)
    for t in X: A.append(dict(source="GSE271769", programme=p, time=t, est=r[f"eff_{t}"], lo=r[f"lo_{t}"], hi=r[f"hi_{t}"], reading=r.reading))
    A.append(dict(source="GSE283556", programme=p, time="8 months", est=b.est, lo=b.lo, hi=b.hi, reading=""))
ax.axhspan(-0.5, 0.5, color="#F0F0F0", zorder=0, lw=0); zero(ax, "y"); ax.axvline(2.65, color="#CCCCCC", lw=0.5, ls=":")
ax.set_xticks([0, 1, 2, 3.3]); ax.set_xticklabels(["1 d", "7 d", "28 d", "8 mo*"]); ax.set_xlim(-0.4, 3.7); ax.set_ylim(-0.8, 5.6)
ax.set_ylabel("Microglia, CCI − sham\n(program score, log$_2$)"); ax.set_xlabel("Time after injury")
ax.legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(-0.2, -0.27), ncol=2, borderaxespad=0, handlelength=1.6, columnspacing=1.0, labelspacing=0.25)
# ---- spatial sections
SPOT = pd.read_csv(S4 / "spatial/GSE313407_exp1_spots.tsv.gz", sep="\t"); LM = pd.read_csv(S4 / "spatial/lesion_landmarks.tsv", sep="\t").set_index("gsm")
SEC = {"GSM9367525": "GSM9367525_L0-33043", "GSM9367528": "GSM9367528_L0-33046"}
def section(g):
    im = np.asarray(Image.open(GEO_IMG / f"{SEC[g]}.tissue_hires_image.png").convert("RGB")); sf = json.loads((GEO_IMG / f"{SEC[g]}.scalefactors_json.json").read_text())
    s = SPOT[SPOT.gsm == g].copy(); s["hx"], s["hy"] = s.px_x * sf["tissue_hires_scalef"], s.px_y * sf["tissue_hires_scalef"]
    d = sf["spot_diameter_fullres"] * sf["tissue_hires_scalef"]; mm = 1000 / s.um_per_px.iloc[0] * sf["tissue_hires_scalef"]
    pad = 2 * d; box = (s.hx.min() - pad, s.hx.max() + pad, s.hy.max() + pad, s.hy.min() - pad)
    return im, s, d, mm, box, sf
def show(ax, g, col=None, cmap=None, vmin=None, vmax=None, he=False, rings=True):
    im, s, d, mm, box, sf = section(g)
    if he: ax.imshow(im, interpolation="lanczos")
    else:
        ax.imshow(np.full_like(im, 255)); v = s[col].clip(vmin, vmax).values
        ec = EllipseCollection(np.full(len(s), d), np.full(len(s), d), np.zeros(len(s)), units="xy", offsets=s[["hx", "hy"]].values, offset_transform=ax.transData,
                               array=v, cmap=cmap, norm=plt.Normalize(vmin, vmax), linewidths=0)
        ax.add_collection(ec)
    ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3]); ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
    if g in LM.index and LM.loc[g, "confidence"] != "none" and rings:
        lx, ly = LM.loc[g, "x_frac"] * im.shape[1], LM.loc[g, "y_frac"] * im.shape[0]
        ax.plot(lx, ly, marker="v", color="#1A1A1A", ms=4, mec="white", mew=0.5)
        for r_ in (0.5, 1.5): ax.add_patch(plt.Circle((lx, ly), r_ * mm, fill=False, ls="--", lw=0.5, ec="#1A1A1A"))
    x0, y0 = box[0] + 0.06 * (box[1] - box[0]), box[2] - 0.05 * (box[2] - box[3])
    ax.plot([x0, x0 + mm], [y0, y0], color="#1A1A1A" if not he else "#1A1A1A", lw=1.2, solid_capstyle="butt"); ax.text(x0 + mm / 2, y0 - 0.02 * (box[2] - box[3]), "1 mm", fontsize=7, ha="center", va="bottom")
    return s, (ec if not he else None)
ax = axmm(84, 9, 41.5, 46); show(ax, "GSM9367525", he=True); ax.set_title("CCI 2 d (GSM9367525), H&E", fontsize=7, pad=2); lab(ax, "b", 84, 5)
ax = axmm(127.5, 9, 41.5, 46); show(ax, "GSM9367528", he=True, rings=False); ax.set_title("Sham 2 d (GSM9367528), H&E", fontsize=7, pad=2); lab(ax, "c", 128, 5)
MAPS = [("d", "GSM9367525", "homeo_microglia", "CCI: microglial homeostatic", "RdBu_r", -4, 4), ("e", "GSM9367528", "homeo_microglia", "Sham: microglial homeostatic", "RdBu_r", -4, 4),
        ("f", "GSM9367525", "dam_lipid", "CCI: DAM/lipid", "RdBu_r", -12, 12), ("g", "GSM9367525", "reactive_astro_pan", "CCI: astrocyte pan-reactive", "RdBu_r", -12, 12)]
Ms = []
for k, (lb, g, col, ttl, cm, vmin, vmax) in enumerate(MAPS):
    ax = axmm(1.5 + k * 42.5, 86, 41.5, 45)
    s, ec = show(ax, g, col, cm, vmin, vmax, rings=(g == "GSM9367525")); ax.set_title(ttl, fontsize=7, pad=2); lab(ax, lb, 3 + k * 42.5, 82)
    Ms.append(s[["gsm", "px_x", "px_y", "dist_um", col]].rename(columns={col: "value"}).assign(variable=col))
    if lb in ("e", "g"):
        cax = axmm(14 + (k - 1) * 42.5, 134, 60, 1.6); cb = fig.colorbar(ec, cax=cax, orientation="horizontal", ticks=[vmin, 0, vmax])
        cb.ax.tick_params(labelsize=7, length=1.5, pad=1.5); cb.set_label(f"Sham-spot SD (d, e: ±4)" if lb == "e" else "Sham-spot SD (f, g: ±12)", fontsize=7, labelpad=1.5)
# ---- i distance profiles
SP = pd.read_csv(S4 / "spatial/spatial_readings.tsv", sep="\t")
sp_p = ["nfkb_cytokine", "ifn_type1", "reactive_astro_pan", "dam_lipid", "homeo_astrocyte", "homeo_microglia"]
BL = ["0-500", "500-1000", "1000-1500", "1500-2500", ">2500"]; XB = [0.25, 0.75, 1.25, 2.0, 3.0]
Bd = []
for i, (an, ttl) in enumerate([("exp1_CCI_vs_sham_d2", "CCI 2 d, set 1 (2 v 3)"), ("S6_exp2ctrlAb_vs_exp1sham_d2", "CCI 2 d, set 2 (4 v 3; same shams)")]):
    ax = axmm(17 + i * 60, 157, 53, 40)
    if i == 0: lab(ax, "h", 4, 152)
    for p in sp_p:
        g = SP[(SP.analysis == an) & (SP.reading == "S1_band") & (SP.conf == "clear+probable") & (SP.quantity == p)].set_index("band").reindex(BL)
        ax.errorbar(XB, g.est, yerr=[g.est - g.lo, g.hi - g.est], fmt="-o", color=c(p), ms=2.2, lw=0.8, elinewidth=0.5, capsize=0, label=PL[p])
        for b_, r in g.iterrows(): Bd.append(dict(analysis=an, programme=p, band=b_, est=r.est, lo=r.lo, hi=r.hi))
    zero(ax, "y"); ax.set_xticks(XB); ax.set_xticklabels(["<0.5", "0.5–1", "1–1.5", "1.5–2.5", ">2.5"], fontsize=7)
    ax.set_xlabel("Distance from lesion landmark (mm)"); ax.set_title(ttl, fontsize=7, pad=2); ax.set_ylim(-3.5, 12)
    if i == 0: ax.set_ylabel("Injured − sham\n(sham-spot SD, 95% CI)")
    else: ax.set_yticklabels([])
h = [plt.Line2D([], [], color=c(p), marker="o", ms=2.5, lw=0.8) for p in sp_p]
fig.legend(h, [PL[p] for p in sp_p], frameon=False, fontsize=7, loc="center left", bbox_to_anchor=(134 / FW, 1 - 177 * SCALE_Y / FH), ncol=1, handlelength=1.6, labelspacing=0.35)
save(fig, "Fig5", {"a": pd.DataFrame(A), "dg_spots": pd.concat(Ms), "h": pd.DataFrame(Bd)})
