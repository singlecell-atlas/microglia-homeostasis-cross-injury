#!/usr/bin/env python3
"""Supplementary Figure 5. Additional spatial analyses (mouse Visium; GSE313407 CCI; GSE254161 photothrombosis).
Source: spatial/spatial_readings.tsv; stage4d/GSE254161_band_means.tsv and GSE254161_extent.tsv.
a  CCI 7 d distance profiles (within-laboratory replication animals, 4 v 3);
b  astrocyte pan-reactive minus DAM at 0.5-1.5 mm (standardised, paired within animal), 2 d and 7 d, both CCI animal sets,
   with the photothrombosis sections (descriptive);
c  photothrombosis 2 d section relative to a separate uninjured section (descriptive example, one section): the marked core is
   depleted and programs peak in the peri-infarct zone;
d  diffuse closed-head injury 7 d, whole section (GSE319409, 6 v 6; spatial/GSE319409_whole_section.tsv);
e  photothrombosis 7 d and 21 d, two sections per time point (descriptive examples; stage4d/GSE254161_band_means.tsv).
The former panel c (IFN/MHC-II vs NF-kB excess-weighted distance; all 95% CIs include zero) was removed in D88; the values
remain in Table S9 (reading S4_weighted_distance_diff)."""
import os  # GLIA_* path variables (publication export)
import sys; sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
from fcommon import *
start()
SP = pd.read_csv(S4 / "spatial/spatial_readings.tsv", sep="\t"); SP = SP[SP.conf == "clear+probable"]
sp_p = ["nfkb_cytokine", "ifn_type1", "reactive_astro_pan", "dam_lipid", "homeo_astrocyte", "homeo_microglia"]
BL = ["0-500", "500-1000", "1000-1500", "1500-2500", ">2500"]; XB = [0.25, 0.75, 1.25, 2.0, 3.0]
FH = 208  # figure height (mm); layout below in mm from the top-left corner (readability re-layout, P7.3)
fig = plt.figure(figsize=(W2, FH * MM)); FW = W2 / MM
def axmm(x, top, w, h): return fig.add_axes([x / FW, 1 - (top + h) / FH, w / FW, h / FH])
def plab(ax, l, x, y):  # panel letter with its right edge at x mm and its baseline at y mm from the top
    b = ax.get_position(); return label(ax, l, dx=(x / FW - b.x0) / b.width, dy=((1 - y / FH) - b.y0) / b.height)
ax = axmm(17, 8, 62, 44); plab(ax, "a", 4, 5); A = []
for p in sp_p:
    g = SP[(SP.analysis == "S6_exp2ctrlAb_vs_exp1sham_d7") & (SP.reading == "S1_band") & (SP.quantity == p)].set_index("band").reindex(BL)
    ax.errorbar(XB, g.est, yerr=[g.est - g.lo, g.hi - g.est], fmt="-o", color=c(p), ms=2.2, lw=0.8, elinewidth=0.5, capsize=0, label=PL[p])
    A += [dict(programme=p, band=b, est=r.est, lo=r.lo, hi=r.hi) for b, r in g.iterrows()]
zero(ax, "y"); ax.set_xticks(XB); ax.set_xticklabels(["<0.5", "0.5–1", "1–1.5", "1.5–2.5", ">2.5"], fontsize=7); ax.set_xlabel("Distance from lesion (mm)")
ax.set_ylabel("Injured − sham (sham-spot SD)"); ax.set_title("CCI 7 d, set 2 (" + str(int(SP[(SP.analysis == "S6_exp2ctrlAb_vs_exp1sham_d7") & (SP.reading == "S1_band")].n_inj.iloc[0])) + " v " + str(int(SP[(SP.analysis == "S6_exp2ctrlAb_vs_exp1sham_d7") & (SP.reading == "S1_band")].n_sham.iloc[0])) + ")", fontsize=7, pad=2); ax.legend(frameon=False, fontsize=7, ncol=2, loc="upper left", bbox_to_anchor=(-0.2, -0.3), borderaxespad=0, handlelength=1.6, columnspacing=1.0, labelspacing=0.25)
S2 = SP[SP.reading == "S2_astro_minus_DAM_mid"]
rows = [("CCI 2 d, set 1", "exp1_CCI_vs_sham_d2"), ("CCI 2 d, set 2", "S6_exp2ctrlAb_vs_exp1sham_d2"), ("CCI 7 d, set 1", "exp1_CCI_vs_sham_d7"), ("CCI 7 d, set 2", "S6_exp2ctrlAb_vs_exp1sham_d7")]
ax = axmm(122, 8, 44, 52); plab(ax, "b", 88, 5); Bd = []
lab, e, lo, hi, col = [], [], [], [], []
for nm, an in rows:
    r = S2[S2.analysis == an]
    if r.empty: continue
    r = r.iloc[0]; lab.append(f"{nm} ({int(r.n_inj)} v {int(r.n_sham)})"); e.append(r.est); lo.append(r.lo); hi.append(r.hi); col.append(c("TBI")); Bd.append(dict(row=nm, est=r.est, lo=r.lo, hi=r.hi))
EX = pd.read_csv(S4D / "GSE254161_extent.tsv", sep="\t")
for r in EX.itertuples(): lab.append(f"Photothrombosis {r.tp.replace('d', ' d')} ({r.section})"); e.append(r.astro_minus_dam_mid); lo.append(r.astro_minus_dam_mid); hi.append(r.astro_minus_dam_mid); col.append(c("Ischaemia")); Bd.append(dict(row=lab[-1], est=r.astro_minus_dam_mid, lo=np.nan, hi=np.nan))
forest(ax, lab, np.array(e), np.array(lo), np.array(hi), col); ax.set_xlabel("Astrocyte pan-reactive − DAM,\n0.5–1.5 mm (SD units)")
G = pd.read_csv(S4D / "GSE254161_band_means.tsv", sep="\t"); G = G[(G.tp == "2d") & (G.band != "whole_section")].set_index("band").reindex(BL)
ax = axmm(17, 88, 62, 42); plab(ax, "c", 4, 84)
for p in sp_p: ax.plot(XB, G[p], "-o", color=c(p), ms=2.2, lw=0.8)
zero(ax, "y"); ax.set_xticks(XB); ax.set_xticklabels(["<0.5", "0.5–1", "1–1.5", "1.5–2.5", ">2.5"], fontsize=7); ax.set_xlabel("Distance from marked lesion center (mm)")
ax.set_ylabel("Section − uninjured section\n(uninjured-spot SD; descriptive)"); ax.set_title("Photothrombosis 2 d: descriptive example (1 section)", fontsize=7, pad=2)

# ---- e diffuse injury (moved from crossinjury_v1 Figure 5c); f photothrombosis 7 d and 21 d (moved from Figure 5d; descriptive)
sp_p = ["nfkb_cytokine", "ifn_type1", "reactive_astro_pan", "dam_lipid", "homeo_astrocyte", "homeo_microglia"]
Dd = pd.read_csv(S4 / "spatial/GSE319409_whole_section.tsv", sep="\t"); Dd = Dd[(Dd.arm == "Veh") & Dd.quantity.isin(sp_p)].set_index("quantity").loc[sp_p].reset_index()
ax = axmm(124, 88, 42, 42); plab(ax, "d", 88, 84)
y = np.arange(len(Dd))[::-1]
for yi, r in zip(y, Dd.itertuples()): ci(ax, r.est, yi, r.lo, r.hi, c(r.quantity))
zero(ax); ax.set_yticks(y); ax.set_yticklabels([PL[q] for q in Dd.quantity], fontsize=7); ax.set_xlim(-1.5, 1.5); ax.set_xticks([-1, 0, 1])
ax.set_xlabel("Diffuse CHI 7 d − sham\n(whole section, sham-spot SD)"); ax.set_title("Diffuse injury, GSE319409 (6 v 6)", fontsize=7, pad=2)
G2 = pd.read_csv(S4D / "GSE254161_band_means.tsv", sep="\t"); G2 = G2[G2.band != "whole_section"]; Gd = []
for i, tp in enumerate(["7d", "21d"]):
    ax = axmm(17 + i * 59, 160, 54, 36)
    if i == 0: plab(ax, "e", 4, 153)
    for p_ in sp_p:
        for (gsm, sec), g in G2[G2.tp == tp].groupby(["gsm", "section"]):
            g = g.set_index("band").reindex(BL); ax.plot(XB, g[p_], "-o", color=c(p_), ms=1.8, lw=0.7, alpha=0.85)
            for b_, v in g[p_].items(): Gd.append(dict(tp=tp, gsm=gsm, section=sec, programme=p_, band=b_, mean=v))
    zero(ax, "y"); ax.set_xticks(XB); ax.set_xticklabels(["<0.5", "0.5–1", "1–1.5", "1.5–2.5", ">2.5"], fontsize=7)
    ax.set_xlabel("Distance from lesion (mm)", fontsize=7); ax.set_title(f"Photothrombosis {tp.replace('d', ' d')}:\n2 sections (descriptive)", fontsize=7, pad=2); ax.set_ylim(-3, 16)
    if i == 0: ax.set_ylabel("Section − uninjured section\n(uninjured-spot SD; descriptive)")
    else: ax.set_yticklabels([])
hh = [plt.Line2D([], [], color=c(p_), marker="o", ms=2.5, lw=0.8) for p_ in sp_p]
fig.legend(hh, [PL[p_] for p_ in sp_p], frameon=False, fontsize=7, loc="center left", bbox_to_anchor=(134 / FW, 1 - 178 / FH), ncol=1, handlelength=1.6, labelspacing=0.35)
save(fig, "FigS5", {"d": Dd, "e": pd.DataFrame(Gd), "a": pd.DataFrame(A), "b": pd.DataFrame(Bd), "c": G.reset_index()})
