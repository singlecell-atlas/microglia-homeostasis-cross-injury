#!/usr/bin/env python3
"""Figure 4. Validation TBI laboratories, in vivo ribosome-bound mRNA and CCR2 deficiency (mouse).
a  validation laboratories (wild-type arms of GSE175430, Hsieh, CCI 4 d; GSE328709, Newell, TBI 7 d): within-stratum and
   least-reactive H shift and fixed-effect pool (95% CI; stage4d/cs_lab_effects_with_validation.tsv, cs_validation_readings.tsv);
b  per-animal mean H in the least-reactive 40% of microglia (control-percentile strata 1-2), each dot one animal
   (stage4d/cs_animals_with_validation.tsv.gz, primary variant);
c  GSE225110 Cx3cr1-CreER RiboTag microglia IP after stroke (Buckwalter laboratory): per-sample log2(CPM+1) of the 15
   homeostatic genes minus the sham mean of each time point (log2 units, fixed scale); right, stroke - sham at 3 d
   (stage4d/bulk_rna_homeostatic_genes.tsv); samples ordered sham then stroke; results/glia_viz/ribotag;
d  per-sample RiboTag program scores relative to the sham mean (dots, one per mouse) with the canonical stroke - sham
   estimate and 95% CI (stage4d/bulk_rna_programmes.tsv); 4 h 11 v 9, 3 d 10 v 10;
e  microglial injury effects in WT and Ccr2-/- mice (CCI 4 d; pseudobulk program scores; perturbation/GSE175430_contrasts.tsv);
f  positive control: monocyte + macrophage fraction of CD45+ cells per mouse (perturbation/GSE175430_composition.tsv)."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start()
fig = plt.figure(figsize=(W2, 170 * MM)); VAL = c("HeldOut"); CTL = c("control")
# ---- a
L = pd.read_csv(S4D / "cs_lab_effects_with_validation.tsv", sep="\t"); L = L[(L.variant == "primary") & (L.cat == "TBI_val")]
V = pd.read_csv(S4D / "cs_validation_readings.tsv", sep="\t"); V = V[V.variant == "primary"]
ax = fig.add_axes([0.12, 0.715, 0.24, 0.25]); label(ax, "a", dx=-0.42, dy=1.05)
rows, A = [], []
for q, ql in [("within", "Within-stratum"), ("lowR_H", "Least-reactive 40%")]:
    for lab in ["Hsieh_UCSF", "Newell_Iowa"]:
        r = L[(L.lab == lab) & (L.quantity == q)].iloc[0]; rows.append((f"{LABN[lab]} ({int(r.n_inj)} v {int(r.n_ctl)})", r.est, r.lo, r.hi, VAL, "D", q))
    v = V[V.quantity == q].iloc[0]; rows.append(("Fixed effect", v.fe_est, v.fe_lo, v.fe_hi, c("Pooled"), "D", q))
y = np.arange(len(rows))[::-1]
for yi, (lab_, e, lo, hi, col, m, q) in zip(y, rows): ci(ax, e, yi, lo, hi, col, marker=m); A.append(dict(quantity=q, row=lab_, est=e, lo=lo, hi=hi))
zero(ax); ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=7); ax.set_xlabel("H-score shift, injured − control\n(control-cell SD, 95% CI)"); ax.set_xlim(-1.5, 0.5)
ax.axhline(2.5, color="#E0E0E0", lw=0.5); ax.text(0.45, 5.45, "Within-stratum", ha="right", fontsize=7, style="italic"); ax.text(0.45, 2.3, "Least-reactive 40%", ha="right", fontsize=7, style="italic")
# ---- b per-animal
CAV = pd.read_csv(S4D / "cs_animals_with_validation.tsv.gz", sep="\t"); CAV = CAV[(CAV.variant == "primary") & CAV.lab.isin(["Hsieh_UCSF", "Newell_Iowa"])]
ax = fig.add_axes([0.45, 0.715, 0.16, 0.25]); label(ax, "b", dx=-0.45, dy=1.05)
Bb = []
for i, lab in enumerate(["Hsieh_UCSF", "Newell_Iowa"]):
    for inj, col, off in [(False, CTL, -0.18), (True, VAL, 0.18)]:
        v = CAV[(CAV.lab == lab) & (CAV.injured == inj)]
        ax.scatter(i + off + np.linspace(-0.05, 0.05, len(v)), v.lowR_H, s=10, color=col, lw=0.3, edgecolors="white", zorder=3)
        ax.plot([i + off - 0.1, i + off + 0.1], [v.lowR_H.mean()] * 2, color="#1A1A1A", lw=0.9)
        for r in v.itertuples(): Bb.append(dict(lab=lab, unit=r.unit, injured=inj, lowR_H=r.lowR_H, Hbar=r.Hbar, n_cells=r.n))
zero(ax, "y"); ax.set_xticks([0, 1]); ax.set_xticklabels(["Hsieh\nCCI 4 d", "Newell\nTBI 7 d"], fontsize=7); ax.set_xlim(-0.5, 1.5)
ax.set_ylabel("Mean H score per animal, least-\nreactive 40% (control-cell SD)", fontsize=7)
_yl = ax.get_ylim(); ax.set_yticks([t for t in ax.get_yticks() if _yl[0] <= t <= _yl[1]]); ax.set_ylim(_yl)   # drop undrawn off-axis ticks (layout only)
ax.scatter([], [], s=10, color=CTL, label="Control"); ax.scatter([], [], s=10, color=VAL, label="Injured"); ax.legend(frameon=False, fontsize=7, loc="upper right", borderaxespad=0.2)
# ---- c RiboTag heatmap
G = pd.read_csv(VIZ / "ribotag/GSE225110_microglia_IP_homeostatic_genes_per_sample.tsv", sep="\t")
E3 = pd.read_csv(S4D / "bulk_rna_homeostatic_genes.tsv", sep="\t"); E3 = E3[E3.dataset == "GSE225110_Microglia_IP_3days"].set_index("gene").est
genes = E3.sort_values().index.tolist()
ax = fig.add_axes([0.69, 0.715, 0.21, 0.25]); label(ax, "c", dx=-0.30, dy=1.05)
blocks, xt, xl, Z = [], [], [], []
x0 = 0
for tp, tl in [("4 hours", "4 h"), ("3 days", "3 d")]:
    g = G[G.time == tp]; M = g.pivot(index="gene", columns="gsm", values="log2cpm").loc[genes]
    tr = g.drop_duplicates("gsm").set_index("gsm").treatment; sham = tr.index[tr == "Sham"]; stroke = tr.index[tr == "Stroke"]
    z = M.sub(M[sham].mean(1), axis=0)[list(sham) + list(stroke)]   # log2 difference from the sham mean (same units as the effect bars)
    Z.append(z.T.assign(time=tl, treatment=tr.loc[z.columns].values).reset_index())
    ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2, extent=(x0 - .5, x0 + z.shape[1] - .5, len(genes) - .5, -.5), interpolation="nearest")
    ax.axvline(x0 + len(sham) - .5, color="#1A1A1A", lw=0.6)
    xt += [x0 + (len(sham) - 1) / 2, x0 + len(sham) + (len(stroke) - 1) / 2]; xl += [f"Sham\n{tl}", f"Stroke\n{tl}"]
    x0 += z.shape[1] + 1
im = ax.images[0]; ax.set_xlim(-.5, x0 - 1.5); ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=7); ax.tick_params(axis="x", length=0)
ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontsize=7, style="italic")
for sp in ax.spines.values(): sp.set_visible(False)
axr = fig.add_axes([0.918, 0.715, 0.052, 0.25], sharey=ax); axr.barh(range(len(genes)), E3.loc[genes].values, color=c("late"), height=0.7)
axr.axvline(0, color="#BBBBBB", lw=0.5); axr.tick_params(labelleft=False, labelsize=7, length=1.5); axr.set_xlabel("Stroke −\nsham, 3 d", fontsize=7); axr.set_xlim(-2, 0.2); axr.set_xticks([-2, 0])
for sp in ["top", "right"]: axr.spines[sp].set_visible(False)
cax = fig.add_axes([0.69, 0.675, 0.12, 0.008]); cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-2, 0, 2]); cb.ax.tick_params(labelsize=7, length=1.5)
cb.set_label("log$_2$(CPM+1) minus sham mean", fontsize=7, labelpad=1)
# ---- d RiboTag per-sample programmes
Sx = pd.read_csv(VIZ / "ribotag/GSE225110_microglia_IP_programmes_per_sample.tsv", sep="\t")
B = pd.read_csv(S4D / "bulk_rna_programmes.tsv", sep="\t"); progs = ["homeo_microglia", "nfkb_cytokine", "ifn_type1", "dam_lipid", "mhc2_antigen"]
ax = fig.add_axes([0.10, 0.385, 0.86, 0.20]); label(ax, "d", dx=-0.06, dy=1.07)
Dd = []
for i, p in enumerate(progs):
    for tp, ds, col, off in [("4 hours", "GSE225110_Microglia_IP_4hours", c("early"), -0.2), ("3 days", "GSE225110_Microglia_IP_3days", c("late"), 0.2)]:
        s = Sx[(Sx.time == tp) & (Sx.programme == p)]; sm = s[s.treatment == "Sham"].score.mean()
        for trt, dx_, fc in [("Sham", -0.07, "white"), ("Stroke", 0.07, col)]:
            v = s[s.treatment == trt].score - sm
            ax.scatter(i + off + dx_ + np.random.default_rng(i).uniform(-0.03, 0.03, len(v)), v, s=6, facecolors=fc, edgecolors=col, lw=0.5, zorder=3)
            for g_, val in zip(s[s.treatment == trt].gsm, v): Dd.append(dict(programme=p, time=tp, treatment=trt, gsm=g_, score_minus_sham_mean=val))
        r = B[(B.dataset == ds) & (B.programme == p)].iloc[0]
        # check the canonical estimate equals the difference of per-sample means
        assert abs((s[s.treatment == "Stroke"].score.mean() - sm) - r.est) < 1e-3, (p, tp)
        ci(ax, i + off + 0.16, r.est, r.lo, r.hi, "#1A1A1A", horizontal=False, ms=2.5)
zero(ax, "y"); ax.set_xticks(range(len(progs))); ax.set_xticklabels([PL[p] for p in progs], fontsize=7); ax.set_xlim(-0.5, len(progs) - 0.5)
ax.set_ylabel("RiboTag program score\nminus sham mean (log$_2$)")
ax.scatter([], [], s=6, facecolors="white", edgecolors="#555555", lw=0.5, label="Sham"); ax.scatter([], [], s=6, color=c("early"), label="Stroke 4 h (11 v 9)")
ax.scatter([], [], s=6, color=c("late"), label="Stroke 3 d (10 v 10)"); ax.plot([], [], "o", color="#1A1A1A", ms=2.5, label="Stroke − sham, 95% CI")
ax.legend(frameon=False, fontsize=7, loc="upper right", ncol=4, bbox_to_anchor=(1.0, 1.12))
# ---- e CCR2
K = pd.read_csv(S4 / "perturbation/GSE175430_contrasts.tsv", sep="\t")
pg = ["homeo_microglia", "dam_lipid", "ifn_type1", "nfkb_cytokine", "mhc2_antigen"]
ax = fig.add_axes([0.19, 0.06, 0.36, 0.24]); label(ax, "e", dx=-0.30, dy=1.10)
D = []
for i, p in enumerate(pg):
    for cn, mfc, off in [("injury_effect_WT", c("TBI"), 0.15), ("injury_effect_KO", "white", -0.15)]:
        r = K[(K.celltype == "Microglia") & (K.programme == p) & (K.contrast == cn)].iloc[0]; ci(ax, r.est, len(pg) - 1 - i + off, r.lo, r.hi, c("TBI"), mfc=mfc)
        D.append(dict(programme=p, contrast=cn, est=r.est, lo=r.lo, hi=r.hi))
    it = K[(K.celltype == "Microglia") & (K.programme == p) & (K.contrast == "interaction")].iloc[0]; D.append(dict(programme=p, contrast="interaction", est=it.est, lo=it.lo, hi=it.hi))
    ax.text(3.7, len(pg) - 1 - i, f"Δ {it.est:+.2f} [{it.lo:.2f}, {it.hi:.2f}]".replace("-", "−"), fontsize=7, va="center", ha="left")
zero(ax); ax.set_yticks(range(len(pg))[::-1]); ax.set_yticklabels([PL[p] for p in pg], fontsize=7); ax.set_xlabel("CCI 4 d − naive, microglia (log$_2$ program score)")
ax.set_xlim(-1.5, 5.6); ax.plot([], [], "o", color=c("TBI"), label="WT (3 v 3)"); ax.plot([], [], "o", mfc="white", color=c("TBI"), label="Ccr2$^{-/-}$ (3 v 2)")
ax.text(3.7, len(pg) - 0.35, "Interaction (KO − WT)", fontsize=7, ha="left", style="italic")
ax.legend(frameon=False, fontsize=7, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, borderaxespad=0, handletextpad=0.2, columnspacing=0.8)
# ---- f positive control, per mouse
cm = pd.read_csv(S4 / "perturbation/GSE175430_composition.tsv", sep="\t")
ax2 = fig.add_axes([0.75, 0.06, 0.23, 0.24]); label(ax2, "f", dx=-0.30, dy=1.10)
grp = [("WT_Control", "WT\nnaive"), ("WT_TBI", "WT\nCCI"), ("KO_Control", "Ccr2$^{-/-}$\nnaive"), ("KO_TBI", "Ccr2$^{-/-}$\nCCI")]
for i, (g_, gl) in enumerate(grp):
    v = cm[cm.group == g_].mac_mono; col = c("TBI") if "TBI" in g_ else CTL
    ax2.scatter(i + np.linspace(-0.06, 0.06, len(v)), v, s=12, facecolors=col if g_.startswith("WT") else "white", edgecolors=col, lw=0.7, zorder=3)
    ax2.plot([i - 0.15, i + 0.15], [v.mean()] * 2, color="#1A1A1A", lw=0.9)
ax2.set_xticks(range(4)); ax2.set_xticklabels([g[1] for g in grp], fontsize=7); ax2.set_ylim(0, None); ax2.set_xlim(-0.5, 3.5)
ax2.set_ylabel("Monocyte + macrophage\nfraction of CD45$^+$ cells"); ax2.set_title("Positive control (per mouse)", fontsize=7, pad=2)
r1 = K[(K.programme == "frac_mac_mono") & (K.contrast == "injury_effect_WT")].iloc[0]; r2 = K[(K.programme == "frac_mac_mono") & (K.contrast == "KO_minus_WT_in_TBI")].iloc[0]
save(fig, "Fig4", {"a": pd.DataFrame(A), "b": pd.DataFrame(Bb), "c_heatmap": pd.concat(Z), "c_effect3d": E3.loc[genes].reset_index(), "d": pd.DataFrame(Dd),
                   "e": pd.DataFrame(D), "f": cm[["sample", "group", "mac_mono"]], "f_contrasts": pd.DataFrame([r1, r2])})
print("QA ok: RiboTag per-sample means reproduce canonical estimates")
