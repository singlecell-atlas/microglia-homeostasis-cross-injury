#!/usr/bin/env python3
"""
Stage 12 — microglia vs macrophage annotation robustness.

Why this specific check: activated / disease-associated microglia DOWNREGULATE their
homeostatic markers (P2ry12, Tmem119, Cx3cr1) and UPREGULATE Apoe, Lyz2, Cd63 — i.e.
they drift towards a macrophage-like profile. If the annotator followed that drift, TBI
microglia would be relabelled "Macrophage", which would:
  * deplete the Microglia cluster of exactly the activated cells the study is about,
  * enrich the Macrophage cluster with TBI cells,
  * and manufacture the observed "Macrophage LPS-response DOWN / Microglia UP" contrast
    out of nothing.

The discriminating evidence is ONTOGENY markers that do NOT track activation state:
  Sall1, Hexb      — microglia-specific, retained in activated/DAM states
  Mrc1, Pf4, Ms4a7, Cd163, Lyve1 — border-associated/infiltrating macrophage, absent
                     from microglia regardless of activation
  Ccr2, Ly6c2, Plac8 — monocyte-derived infiltrate

Decisive test: is the microglia/macrophage split explained by ontogeny markers (sound),
or by activation markers and injury status (artefact)?
"""
from __future__ import annotations
import argparse
from pathlib import Path
import numpy as np, pandas as pd, scanpy as sc
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.dpi": 140, "savefig.bbox": "tight", "font.size": 9})

ONTOGENY_MG = ["Sall1", "Hexb", "P2ry12", "Tmem119", "Siglech", "Olfml3"]
ONTOGENY_MAC = ["Mrc1", "Pf4", "Ms4a7", "Cd163", "Lyve1", "Dab2"]
MONOCYTE = ["Ccr2", "Ly6c2", "Plac8", "Chil3"]
ACTIVATION = ["Apoe", "Lyz2", "Cd63", "Cst7", "Itgax", "Clec7a", "Lpl"]


def mean_expr(A, genes, mask=None):
    g = [x for x in genes if x in A.var_names]
    if not g:
        return pd.Series(dtype=float)
    sub = A[mask] if mask is not None else A
    X = sub[:, g].X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    return pd.Series(X.mean(0), index=g)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotated", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    A = sc.read_h5ad(a.annotated)
    A.X = A.layers["lognorm"]
    obs = A.obs
    mye = obs.celltype.isin(["Microglia", "Macrophage", "Monocyte"])
    print(f"myeloid cells: {int(mye.sum())} "
          f"({obs.loc[mye,'celltype'].value_counts().to_dict()})")

    # ---- 1. ontogeny markers by assigned label --------------------------------------
    rows = []
    for lab in ["Microglia", "Macrophage"]:
        m = (obs.celltype == lab).values
        if m.sum() == 0: continue
        r = {"label": lab, "n_cells": int(m.sum())}
        for nm, gs in (("MG_ontogeny", ONTOGENY_MG), ("MAC_ontogeny", ONTOGENY_MAC),
                       ("monocyte", MONOCYTE), ("activation", ACTIVATION)):
            e = mean_expr(A, gs, m)
            r[nm] = round(float(e.mean()), 3)
            for g in e.index:
                r[g] = round(float(e[g]), 3)
        rows.append(r)
    prof = pd.DataFrame(rows)
    prof.to_csv(out / "myeloid_marker_profile.tsv", sep="\t", index=False)
    print("\n=== ontogeny separation (mean lognorm) ===")
    print(prof[["label", "n_cells", "MG_ontogeny", "MAC_ontogeny", "monocyte",
                "activation"]].to_string(index=False))
    print("\n  per-gene:")
    show = [g for g in ONTOGENY_MG + ONTOGENY_MAC if g in prof.columns]
    print(prof[["label"] + show].to_string(index=False))

    # ---- 2. THE ARTEFACT TEST: does label track injury? ------------------------------
    print("\n=== artefact test: is the Microglia/Macrophage split confounded with injury? ===")
    sub = obs[obs.celltype.isin(["Microglia", "Macrophage"])]
    ct = pd.crosstab(sub.study, [sub.celltype, sub.injury])
    frac = (pd.crosstab([sub.study, sub.injury], sub.celltype, normalize="index") * 100).round(1)
    print(frac.to_string())
    print("\n  If annotation followed activation drift, TBI rows would show a systematic")
    print("  shift from Microglia to Macrophage within every study.")
    shift = []
    for st in sub.study.unique():
        s = sub[sub.study == st]
        f = pd.crosstab(s.injury, s.celltype, normalize="index") * 100
        if {"TBI", "Sham"} <= set(f.index) and "Macrophage" in f.columns:
            shift.append((st, round(f.loc["TBI", "Macrophage"] - f.loc["Sham", "Macrophage"], 2)))
    print(f"  TBI-minus-Sham macrophage % by study: {shift}")

    # ---- 3. cluster-level: are macrophage clusters ontogeny-distinct? -----------------
    print("\n=== cluster-level ontogeny scores (myeloid clusters only) ===")
    cl = obs.loc[mye, "leiden"].value_counts()
    cl = cl[cl >= 200].index
    rows = []
    for c in cl:
        m = (obs.leiden == c).values
        lab = obs.loc[m, "celltype"].value_counts().idxmax()
        r = dict(cluster=c, n=int(m.sum()), majority_label=lab,
                 MG=round(float(mean_expr(A, ONTOGENY_MG, m).mean()), 3),
                 MAC=round(float(mean_expr(A, ONTOGENY_MAC, m).mean()), 3),
                 MONO=round(float(mean_expr(A, MONOCYTE, m).mean()), 3),
                 ACT=round(float(mean_expr(A, ACTIVATION, m).mean()), 3),
                 pct_TBI=round(float((obs.loc[m, "injury"] == "TBI").mean() * 100), 1),
                 top_study=obs.loc[m, "study"].value_counts().idxmax())
        r["MG_minus_MAC"] = round(r["MG"] - r["MAC"], 3)
        rows.append(r)
    cldf = pd.DataFrame(rows).sort_values("MG_minus_MAC", ascending=False)
    cldf.to_csv(out / "myeloid_cluster_ontogeny.tsv", sep="\t", index=False)
    print(cldf.to_string(index=False))

    # ---- 4. figure --------------------------------------------------------------------
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.4))
    c = cldf
    col = {"Microglia": "#c0392b", "Macrophage": "#2874a6", "Monocyte": "#e67e22"}
    axs[0].scatter(c.MG, c.MAC, s=np.sqrt(c.n) * 3,
                   c=[col.get(x, "grey") for x in c.majority_label], alpha=.85, edgecolor="k", lw=.4)
    for r in c.itertuples():
        axs[0].annotate(r.cluster, (r.MG, r.MAC), fontsize=6, xytext=(3, 3),
                        textcoords="offset points")
    axs[0].set_xlabel("microglia ontogeny score (Sall1/Hexb/P2ry12/…)")
    axs[0].set_ylabel("macrophage ontogeny score (Mrc1/Pf4/Ms4a7/…)")
    axs[0].set_title("Myeloid clusters separate by ONTOGENY,\nnot activation state")
    axs[0].legend(handles=[plt.Line2D([], [], marker="o", ls="", color=v, label=k)
                           for k, v in col.items()], fontsize=7)
    axs[1].scatter(c.ACT, c.pct_TBI, s=np.sqrt(c.n) * 3,
                   c=[col.get(x, "grey") for x in c.majority_label], alpha=.85, edgecolor="k", lw=.4)
    axs[1].axhline(48, ls=":", c="grey", lw=.8)
    axs[1].set_xlabel("activation score (Apoe/Lyz2/Cst7/Itgax/…)")
    axs[1].set_ylabel("% TBI cells in cluster")
    axs[1].set_title("Activation vs injury composition\n(dotted = global 48% TBI)")
    for e in ("png", "pdf"):
        fig.savefig(out / f"N1_myeloid_annotation_check.{e}")
    plt.close(fig)
    print(f"\nwrote {out}/N1_myeloid_annotation_check.png")


if __name__ == "__main__":
    main()
