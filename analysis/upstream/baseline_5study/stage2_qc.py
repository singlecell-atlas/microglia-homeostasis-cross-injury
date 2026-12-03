#!/usr/bin/env python3
"""
Stage 2 — per-study QC for P0003.

Hard rule: thresholds are derived PER STUDY, never globally. Sequencing depth spans ~40x
across this cohort (GSE290150 ~700M reads/sample vs GSE206940 ~17M), so any global cut
would delete the shallow studies wholesale while barely touching the deep ones.

Per sample: load STARsolo GeneFull filtered matrix, compute QC metrics, flag doublets.
Per study: derive MAD-based thresholds from that study's own cell distribution, apply,
and write one AnnData per study plus a QC table and figures.

Mitochondrial genes in mouse are lowercase 'mt-'. '^MT-' matches nothing and silently
disables the filter — this script asserts a non-zero match and refuses to continue.

Usage:
  stage2_qc.py --solo-dir <quant/solo> --metadata <canonical.tsv> --out <dir> [--mad 5]
"""
from __future__ import annotations
import argparse, csv, sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import scanpy as sc
import anndata as ad
import pandas as pd


def load_metadata(path):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    by_sample = {}
    for r in rows:
        by_sample.setdefault(r["sample"], r)   # one row per sample (runs collapse)
    return by_sample


def find_matrix(sample_dir: Path):
    for feature in ("GeneFull", "Gene"):
        for which in ("filtered", "raw"):
            d = sample_dir / "Solo.out" / feature / which
            if (d / "matrix.mtx").exists() or (d / "matrix.mtx.gz").exists():
                return d, f"{feature}/{which}"
    return None, None


def read_starsolo(d: Path):
    """Read a STARsolo matrix directory.

    scanpy.read_10x_mtx cannot: it expects either gzipped v3 files or legacy
    'genes.tsv'. STARsolo writes v3-style 'features.tsv' UNCOMPRESSED, which matches
    neither branch. Read it directly instead of gzipping 40+ matrices to suit the reader.
    Matrix is genes x cells, so it is transposed to the AnnData cells x genes convention.
    """
    def _p(stem):
        for cand in (d / stem, d / f"{stem}.gz"):
            if cand.exists():
                return cand
        raise FileNotFoundError(f"{stem}[.gz] not found in {d}")

    A = sc.read_mtx(_p("matrix.mtx")).T
    feats = pd.read_csv(_p("features.tsv"), sep="\t", header=None)
    bcs = pd.read_csv(_p("barcodes.tsv"), sep="\t", header=None)
    # features.tsv: gene_id, gene_symbol, feature_type
    symbols = feats[1] if feats.shape[1] > 1 else feats[0]
    A.var_names = symbols.astype(str).values
    A.var["gene_id"] = feats[0].astype(str).values
    A.obs_names = bcs[0].astype(str).values
    A.var_names_make_unique()
    return A


def mad_bounds(x, n_mad):
    """Median +/- n*MAD on log1p scale; robust to the long right tail of UMI counts."""
    lx = np.log1p(x)
    med = np.median(lx)
    mad = np.median(np.abs(lx - med)) * 1.4826
    if mad == 0:
        return 0.0, float("inf")
    return float(np.expm1(med - n_mad * mad)), float(np.expm1(med + n_mad * mad))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--solo-dir", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mad", type=float, default=5.0)
    ap.add_argument("--mito-prefix", default="mt-")
    ap.add_argument("--min-cells-per-sample", type=int, default=100)
    a = ap.parse_args()

    out = Path(a.out); (out / "figures").mkdir(parents=True, exist_ok=True)
    meta = load_metadata(a.metadata)
    solo = Path(a.solo_dir)

    per_study = defaultdict(list)
    qc_rows = []

    for sdir in sorted(p for p in solo.iterdir() if p.is_dir()):
        sample = sdir.name
        if sample not in meta:
            print(f"  SKIP {sample}: not in canonical metadata", file=sys.stderr)
            continue
        d, which = find_matrix(sdir)
        if d is None:
            print(f"  SKIP {sample}: no matrix", file=sys.stderr)
            qc_rows.append(dict(sample=sample, status="NO_MATRIX"))
            continue

        A = read_starsolo(d)
        A.obs_names = [f"{sample}:{b}" for b in A.obs_names]

        m = meta[sample]
        for k in ("study", "tissue", "timepoint", "injury", "drug", "temperature",
                  "model", "deg_eligible"):
            A.obs[k] = m.get(k, "")
        A.obs["sample"] = sample

        mito = A.var_names.str.startswith(a.mito_prefix)
        if mito.sum() == 0:
            sys.exit(f"FATAL {sample}: mito prefix {a.mito_prefix!r} matched 0 of "
                     f"{A.n_vars} genes — mito QC would be a silent no-op")
        A.var["mt"] = mito
        sc.pp.calculate_qc_metrics(A, qc_vars=["mt"], inplace=True, log1p=False, percent_top=None)

        # Doublets: per sample, since doublet rate scales with loading density.
        try:
            sc.pp.scrublet(A, verbose=False)
        except Exception as e:                       # tiny samples can fail to converge
            print(f"  scrublet failed for {sample}: {e}", file=sys.stderr)
            A.obs["predicted_doublet"] = False
            A.obs["doublet_score"] = np.nan

        qc_rows.append(dict(
            sample=sample, study=m["study"], status="OK", matrix=which,
            n_cells_raw=int(A.n_obs), n_genes_detected=int((A.X.sum(0) > 0).sum()),
            median_umi=float(np.median(A.obs["total_counts"])),
            median_genes=float(np.median(A.obs["n_genes_by_counts"])),
            median_pct_mt=float(np.median(A.obs["pct_counts_mt"])),
            pct_doublet=float(100 * np.mean(A.obs.get("predicted_doublet", False))),
        ))
        per_study[m["study"]].append(A)
        print(f"  {sample}: {A.n_obs} cells, median UMI "
              f"{np.median(A.obs['total_counts']):.0f}, %mt "
              f"{np.median(A.obs['pct_counts_mt']):.1f}")

    pd.DataFrame(qc_rows).to_csv(out / "qc_per_sample.tsv", sep="\t", index=False)

    summary = []
    for study, mats in sorted(per_study.items()):
        S = ad.concat(mats, join="outer", label=None, index_unique=None)
        n0 = S.n_obs

        # thresholds from THIS study only
        lo_umi, hi_umi = mad_bounds(S.obs["total_counts"].values, a.mad)
        lo_gene, hi_gene = mad_bounds(S.obs["n_genes_by_counts"].values, a.mad)
        mt_med = np.median(S.obs["pct_counts_mt"])
        mt_mad = np.median(np.abs(S.obs["pct_counts_mt"] - mt_med)) * 1.4826
        mt_hi = min(float(mt_med + a.mad * mt_mad) if mt_mad > 0 else 20.0, 20.0)

        keep = (
            (S.obs["total_counts"] >= max(lo_umi, 200))
            & (S.obs["total_counts"] <= hi_umi)
            & (S.obs["n_genes_by_counts"] >= max(lo_gene, 100))
            & (S.obs["n_genes_by_counts"] <= hi_gene)
            & (S.obs["pct_counts_mt"] <= mt_hi)
            & (~S.obs.get("predicted_doublet", pd.Series(False, index=S.obs_names)).astype(bool))
        )
        F = S[keep].copy()

        # a sample that loses almost everything is a data problem, not a QC success
        per_sample_kept = F.obs["sample"].value_counts()
        dropped = [s for s in S.obs["sample"].unique()
                   if per_sample_kept.get(s, 0) < a.min_cells_per_sample]

        F.write_h5ad(out / f"{study}_qc.h5ad")
        summary.append(dict(
            study=study, n_samples=int(S.obs["sample"].nunique()),
            cells_before=int(n0), cells_after=int(F.n_obs),
            frac_kept=round(F.n_obs / n0, 3),
            umi_lo=round(max(lo_umi, 200), 1), umi_hi=round(hi_umi, 1),
            gene_lo=round(max(lo_gene, 100), 1), gene_hi=round(hi_gene, 1),
            pct_mt_hi=round(mt_hi, 2),
            samples_below_min=";".join(dropped) or "-",
        ))
        print(f"{study}: {n0} -> {F.n_obs} cells ({F.n_obs/n0:.1%}) "
              f"UMI[{max(lo_umi,200):.0f},{hi_umi:.0f}] mt<={mt_hi:.1f}%")

    pd.DataFrame(summary).to_csv(out / "qc_per_study.tsv", sep="\t", index=False)
    print(f"\nwrote {out}/qc_per_study.tsv and one .h5ad per study")

    bad = [r for r in summary if r["frac_kept"] < 0.3]
    if bad:
        print("\nWARNING - studies retaining <30% of cells (inspect before proceeding):",
              file=sys.stderr)
        for r in bad:
            print(f"  {r['study']}: {r['frac_kept']:.1%}", file=sys.stderr)


if __name__ == "__main__":
    main()
