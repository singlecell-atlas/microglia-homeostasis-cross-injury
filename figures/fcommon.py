"""Shared helpers for the figures (figure-style profile figures/figstyle.toml; vendored module figures/figstyle.py). Display text: American English.
Environment: GLIA_REPO_ROOT (repository root, default "."), GLIA_FIGURE_OUTPUT_DIR (where figure packages are written; default figures/,
which overwrites the shipped files), GLIA_GSE313407_DIR (deposited GEO images for Figure 5b,c; default external/GSE313407)."""
import os, sys
from pathlib import Path
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures"))
os.environ["FIGSTYLE_PROFILE"] = os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "figures/figstyle.toml")
import figstyle
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); RES = P / "results"; S4 = RES / "discovery_s4"; S4D = S4 / "stage4d"
FIG = Path(os.environ.get("GLIA_FIGURE_OUTPUT_DIR", str(P / "figures"))); VIZ = RES / "glia_viz"
GEO_IMG = Path(os.environ.get("GLIA_GSE313407_DIR", str(P / "external/GSE313407")))   # third-party images, not distributed (external/README.md)
MM = 1 / 25.4; W2 = float(os.environ.get("FIG_W2_MM", 170)) * MM; W1 = float(os.environ.get("FIG_W1_MM", 85)) * MM  # GigaScience 170/85 mm
PL = {"homeo_microglia": "Microglial homeostatic", "nfkb_cytokine": "NF-κB/cytokine", "ifn_type1": "Type I IFN", "dam_lipid": "DAM/lipid",
      "mhc2_antigen": "MHC-II", "complement": "Complement", "reactive_astro_pan": "Astrocyte pan-reactive", "homeo_astrocyte": "Astrocyte homeostatic",
      "proliferation": "Proliferation", "lipid_handling": "Lipid handling", "glycolysis": "Glycolysis", "er_stress_upr": "ER stress",
      "ribosome_biogenesis": "Ribosome biogenesis", "ribosomal_proteins": "Ribosomal proteins", "oxphos_nuclear": "OXPHOS (nuclear)",
      "heat_shock": "Heat shock", "isr_atf4": "ISR/ATF4", "cholesterol_synthesis": "Cholesterol synthesis", "dissociation_ieg": "Dissociation IEG",
      "homeo_oligodendrocyte": "Oligodendrocyte homeostatic", "homeo_endothelial_bbb": "Endothelial/BBB", "homeo_pericyte": "Pericyte homeostatic",
      "homeo_neuron_synaptic": "Neuronal synaptic", "homeo_opc": "OPC homeostatic", "oxphos_mito_encoded": "OXPHOS (mito-encoded)"}
LABN = {"Jha_Pitt": "Jha", "Ji_Petretto": "Ji (sn)", "Dietrich_Miami": "Dietrich", "Yang_UCLA": "Yang", "Hao": "Hao", "Lv": "Lv", "Dong": "Dong (sn)",
        "ZhangW": "Zhang W", "LiP": "Li P", "Ninkovic": "Ninkovic (stab)", "Hsieh_UCSF": "Hsieh", "Newell_Iowa": "Newell"}
CATC = {"TBI": "TBI", "Ischaemia": "Ischaemia", "StabWound": "StabWound", "TBI_val": "HeldOut"}
def start():
    Pr = figstyle.apply(); plt.rcParams["figure.constrained_layout.use"] = False
    plt.rcParams.update({"mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial", "axes.unicode_minus": True})
    return Pr
def c(name): return figstyle.color(name)
def label(ax, l, dx=None, dy=None): return figstyle.panel_label(ax, l, dx=dx, dy=dy)
def zero(ax, axis="x"): (ax.axvline if axis == "x" else ax.axhline)(0, color="#BBBBBB", lw=0.5, zorder=0)
def ci(ax, x, y, lo, hi, color, marker="o", horizontal=True, ms=3, lw=0.7, **kw):
    x, y, lo, hi = (np.atleast_1d(np.asarray(v, float)) for v in (x, y, lo, hi))
    if horizontal: return ax.errorbar(x, y, xerr=[np.asarray(x) - np.asarray(lo), np.asarray(hi) - np.asarray(x)], fmt=marker, color=color, ms=ms, elinewidth=lw, capsize=0, **kw)
    return ax.errorbar(x, y, yerr=[np.asarray(y) - np.asarray(lo), np.asarray(hi) - np.asarray(y)], fmt=marker, color=color, ms=ms, elinewidth=lw, capsize=0, **kw)
def save(fig, name, data=None):
    d = FIG / name; d.mkdir(exist_ok=True)
    for old in d.glob(f"{name}_data_*.tsv"): old.unlink()   # no stale panel files survive a re-render
    if data is not None:
        for k, v in data.items(): v.to_csv(d / f"{name}_data_{k}.tsv", sep="\t", index=False)
    return figstyle.save(fig, d / name, strict=False)
def forest(ax, labels, est, lo, hi, colors, markers=None, mfc=None, fs=7):
    y = np.arange(len(labels))[::-1]
    for i, yi in enumerate(y):
        ci(ax, est[i], yi, lo[i], hi[i], colors[i] if isinstance(colors, (list, tuple, np.ndarray)) else colors,
           marker=(markers[i] if markers is not None else "o"), mfc=(mfc[i] if mfc is not None else None))
    zero(ax); ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=fs); return y

CATN = {"TBI": "TBI", "Ischaemia": "Ischemia", "StabWound": "Stab wound", "TBI_val": "Validation TBI"}
# cell-type groups for landscape panels (annotation unchanged; display grouping only)
CTG = {"Microglia": "Microglia", "Macrophage": "MacMono", "Monocyte": "MacMono", "Neutrophil": "Neutrophil", "Dendritic": "OtherImmune",
       "T_cell": "OtherImmune", "B_cell": "OtherImmune", "NK_cell": "OtherImmune", "Endothelial": "Endothelial", "Lymphatic_EC": "Endothelial",
       "Pericyte": "Mural", "SMC": "Mural", "Fibroblast": "Mural", "Astrocyte": "Astrocyte", "Oligodendrocyte": "OligoLineage", "OPC": "OligoLineage"}
CTG_ORDER = ["Endothelial", "Microglia", "Astrocyte", "Neutrophil", "MacMono", "Mural", "OtherImmune", "OligoLineage", "Other"]
CTGN = {"Endothelial": "Endothelial", "Microglia": "Microglia", "Astrocyte": "Astrocytes", "Neutrophil": "Neutrophils", "MacMono": "Macrophages/monocytes",
        "Mural": "Mural/fibroblasts", "OtherImmune": "Other immune", "OligoLineage": "Oligodendrocyte lineage", "Other": "Other/unassigned"}
def ctg(x): return CTG.get(x, "Other")
def ctg_color(g): return "#CFCFCF" if g == "Other" else c(g)
def umap_ax(ax, xy=None):
    ax.set_xticks([]); ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
    if xy is not None:
        x0, y0 = np.nanmin(xy[:, 0]), np.nanmin(xy[:, 1]); L = 0.18 * (np.nanmax(xy[:, 0]) - x0)
        ax.annotate("", (x0 + L, y0), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.5, color="#555555"))
        ax.annotate("", (x0, y0 + L), (x0, y0), arrowprops=dict(arrowstyle="-|>", lw=0.5, color="#555555"))
        ax.text(x0, y0 - 0.02 * L * 5, "UMAP1", fontsize=7, va="top", color="#555555"); ax.text(x0 - 0.02 * L * 5, y0, "UMAP2", fontsize=7, rotation=90, ha="right", color="#555555")
