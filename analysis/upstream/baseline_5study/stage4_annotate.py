#!/usr/bin/env python3
"""
Stage 4 — cell-type annotation. This is a QC GATE, not a labelling convenience.

Requirements enforced here:
  * scoring uses NORMALIZED expression (lognorm layer), never raw counts — raw counts
    make scores track sequencing depth, so the deepest study wins every cluster;
  * scores are z-normalised ACROSS cell types within each cluster, so a panel with more
    genes or higher baseline expression cannot dominate by construction;
  * a cluster is labelled only if the top score clears an absolute threshold AND beats
    the runner-up by a margin — otherwise it becomes "Unknown";
  * "Unknown" is a mandatory outcome, never suppressed;
  * marker-panel coverage is validated against the reference and BLOCKS on failure —
    a panel whose genes are absent scores 0 everywhere and silently mislabels;
  * tissue-specific panels: meninges is immune/fibroblast-dominated, brain parenchyma is
    glia/neuron-dominated; scoring meninges against a neuron panel invents neurons.

Usage:
  stage4_annotate.py --in stage3/integrated.h5ad --out stage4 [--min-score 0.5] [--margin 0.25]
"""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

# Mouse markers. Panels are deliberately small and canonical — a long panel dilutes the
# score with weakly specific genes.
PANELS = {
    "Microglia":        ["Cx3cr1", "P2ry12", "Tmem119", "Csf1r", "Hexb", "Siglech", "Sall1"],
    "Macrophage":       ["Mrc1", "Pf4", "Ms4a7", "Cd163", "Lyz2", "Apoe"],
    "Monocyte":         ["Ly6c2", "Ccr2", "Plac8", "Chil3"],
    "Neutrophil":       ["S100a8", "S100a9", "Retnlg", "Mmp9"],
    "T_cell":           ["Cd3e", "Cd3d", "Cd8a", "Trbc2", "Lck"],
    "B_cell":           ["Cd79a", "Cd79b", "Ms4a1", "Igkc"],
    "NK_cell":          ["Ncr1", "Klrb1c", "Gzma", "Prf1"],
    "Dendritic":        ["Cd209a", "H2-Ab1", "Flt3", "Zbtb46"],
    "Astrocyte":        ["Aqp4", "Gja1", "Slc1a2", "Slc1a3", "Gfap", "Aldh1l1"],
    "Oligodendrocyte":  ["Plp1", "Mbp", "Mog", "Mag", "Cnp", "Cldn11"],
    "OPC":              ["Pdgfra", "Cspg4", "Olig1", "Olig2", "Sox10"],
    "Neuron_Ex":        ["Slc17a7", "Satb2", "Neurod6", "Camk2a"],
    "Neuron_In":        ["Gad1", "Gad2", "Slc32a1", "Dlx1"],
    "Neuron_pan":       ["Snap25", "Syt1", "Rbfox3", "Syn1", "Meg3"],
    "Endothelial":      ["Cldn5", "Pecam1", "Flt1", "Ly6c1", "Slco1a4"],
    "Pericyte":         ["Pdgfrb", "Rgs5", "Kcnj8", "Anpep"],
    "SMC":              ["Acta2", "Tagln", "Myh11"],
    "Fibroblast":       ["Col1a1", "Col1a2", "Dcn", "Lum", "Pdgfra"],
    "Ependymal":        ["Foxj1", "Hdc", "Tmem212", "Ccdc153"],
    "Lymphatic_EC":     ["Prox1", "Lyve1", "Flt4", "Pdpn"],
    "Erythrocyte":      ["Hba-a1", "Hbb-bs", "Alas2"],
}

# Panels that are implausible in a given tissue are excluded rather than allowed to win
# a cluster by noise.
TISSUE_EXCLUDE = {
    "meninges": {"Neuron_Ex", "Neuron_In", "Neuron_pan", "Ependymal", "OPC"},
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-score", type=float, default=0.5,
                    help="z-normalised score the winner must clear")
    ap.add_argument("--margin", type=float, default=0.25,
                    help="how far the winner must beat the runner-up")
    ap.add_argument("--min-coverage", type=float, default=0.6,
                    help="min fraction of a panel's genes that must exist in the data")
    ap.add_argument("--cluster-key", default="leiden")
    a = ap.parse_args()

    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    A = sc.read_h5ad(a.inp)
    print(f"loaded {A.n_obs} cells x {A.n_vars} genes; clusters={A.obs[a.cluster_key].nunique()}")

    # --- scoring must use normalized expression -------------------------------------
    if "lognorm" not in A.layers:
        sys.exit("FATAL: no 'lognorm' layer — annotation must not score raw counts")
    A.X = A.layers["lognorm"].copy()
    xm = A.X[:100].toarray() if hasattr(A.X, "toarray") else np.asarray(A.X[:100])
    if np.allclose(xm, np.round(xm)) and xm.max() > 50:
        sys.exit("FATAL: 'lognorm' layer looks like raw counts — refusing to score")
    print("  verified scoring matrix is normalized")

    # --- marker coverage gate --------------------------------------------------------
    cov, usable, failed = {}, {}, []
    for ct, genes in PANELS.items():
        present = [g for g in genes if g in A.var_names]
        c = len(present) / len(genes)
        cov[ct] = {"n_panel": len(genes), "n_present": len(present),
                   "coverage": round(c, 3), "missing": [g for g in genes if g not in A.var_names]}
        if c < a.min_coverage or len(present) < 2:
            failed.append(f"{ct}: coverage {c:.0%} ({len(present)}/{len(genes)})")
        else:
            usable[ct] = present
    json.dump(cov, open(out / "marker_coverage.json", "w"), indent=2)
    print(f"  marker panels usable: {len(usable)}/{len(PANELS)}")
    if failed:
        print("  panels below coverage threshold (excluded):", file=sys.stderr)
        for f in failed:
            print("    -", f, file=sys.stderr)
    # BLOCK if the reference and panels disagree so badly that annotation is meaningless
    if len(usable) < 0.7 * len(PANELS):
        sys.exit(f"ANNOTATION GATE FAILED: only {len(usable)}/{len(PANELS)} panels have "
                 f">={a.min_coverage:.0%} marker coverage — check gene naming/reference")

    # --- score every cell against every usable panel ---------------------------------
    for ct, genes in usable.items():
        sc.tl.score_genes(A, gene_list=genes, score_name=f"sc_{ct}", use_raw=False)

    S = A.obs[[f"sc_{ct}" for ct in usable]].copy()
    S.columns = list(usable)
    S[a.cluster_key] = A.obs[a.cluster_key].values
    S["tissue"] = A.obs["tissue"].values if "tissue" in A.obs else "na"

    # cluster-level mean score, then z-normalise ACROSS cell types within the cluster
    cl_mean = S.groupby(a.cluster_key, observed=True)[list(usable)].mean()
    z = cl_mean.sub(cl_mean.mean(axis=1), axis=0).div(cl_mean.std(axis=1).replace(0, np.nan), axis=0)

    # dominant tissue per cluster, used to mask implausible panels
    dom_tissue = S.groupby(a.cluster_key, observed=True)["tissue"].agg(
        lambda s: s.value_counts().idxmax())

    rows = []
    for cl in z.index:
        zz = z.loc[cl].copy()
        excl = TISSUE_EXCLUDE.get(str(dom_tissue.get(cl, "")).lower(), set())
        for e in excl:
            if e in zz.index:
                zz[e] = np.nan
        zz = zz.dropna().sort_values(ascending=False)
        if len(zz) < 2:
            label, top, second = "Unknown", np.nan, np.nan
        else:
            top, second = float(zz.iloc[0]), float(zz.iloc[1])
            label = zz.index[0] if (top >= a.min_score and (top - second) >= a.margin) else "Unknown"
        rows.append(dict(cluster=cl, label=label, top_type=zz.index[0] if len(zz) else "-",
                         top_z=round(top, 3) if top == top else None,
                         second_type=zz.index[1] if len(zz) > 1 else "-",
                         second_z=round(second, 3) if second == second else None,
                         margin=round(top - second, 3) if top == top and second == second else None,
                         n_cells=int((S[a.cluster_key] == cl).sum()),
                         dominant_tissue=dom_tissue.get(cl, "na")))
    ann = pd.DataFrame(rows).sort_values("cluster")
    ann.to_csv(out / "cluster_annotation.tsv", sep="\t", index=False)

    mapping = dict(zip(ann.cluster.astype(str), ann.label))
    A.obs["celltype"] = A.obs[a.cluster_key].astype(str).map(mapping).fillna("Unknown")
    cl_mean.to_csv(out / "cluster_scores_raw.tsv", sep="\t")
    z.to_csv(out / "cluster_scores_z.tsv", sep="\t")
    A.write_h5ad(out / "annotated.h5ad")

    n_unknown = int((ann.label == "Unknown").sum())
    cells_unknown = int(ann.loc[ann.label == "Unknown", "n_cells"].sum())
    frac_unknown = cells_unknown / A.n_obs
    print(f"\nclusters labelled: {len(ann)-n_unknown}/{len(ann)}   Unknown clusters: {n_unknown}")
    print(f"cells in Unknown: {cells_unknown} ({frac_unknown:.1%})")
    print(A.obs["celltype"].value_counts().to_string())

    # --- annotation quality gate ------------------------------------------------------
    if frac_unknown > 0.30:
        sys.exit(f"\nANNOTATION GATE FAILED: {frac_unknown:.1%} of cells are Unknown "
                 f"(>30%). Clustering resolution or marker panels need revision before "
                 f"any downstream analysis.")
    print("\nANNOTATION GATE PASSED")


if __name__ == "__main__":
    main()
