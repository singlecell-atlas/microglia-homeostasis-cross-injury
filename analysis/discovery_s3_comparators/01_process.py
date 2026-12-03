#!/usr/bin/env python3
"""discovery_s3_comparators / 01: per-study processing of a comparator dataset with the UNCHANGED v4 code.

  1. stage   per-library matrix triplets under <CMP>/m03/raw/<S>/files (symlinks; GSE349751's aggregated h5 is split into
             libraries with its aggregation table) and the sample table <CMP>/m03/meta/expansion_sample_metadata.tsv
  2. m03     analysis/upstream/expanded_8study/m03_study_pipeline.py imported as a module, data root (EXP) redirected to <CMP>/m03:
             same QC, clustering, marker panels, annotation gates, myeloid ontogeny audit and pseudobulk
  3. clean   analysis/upstream/contamination_v4/01_cells.py executed with two path substitutions only (input h5ad, output dir):
             same scrublet doublets, ambiguous-cell rule, proxy ambient profile and pseudobulk variants (clean, clean_amb, ...)
No parameter differs from v4 (docs/analysis_plans/stage3_analysis_plan.md §2). Run on gpu-03 (data are node-local there):
  apptainer exec ... scanpy.sif python 01_process.py --study GSE174574
"""
import argparse, gzip, os, re, sys, shutil
from pathlib import Path
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp

P = Path(os.environ.get("GLIA_REPO_ROOT", "."))
CMP = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "comparators"))
ap = argparse.ArgumentParser(); ap.add_argument("--study", required=True); ap.add_argument("--step", default="all", choices=["all", "stage", "m03", "clean"])
a = ap.parse_args(); S = a.study
meta_all = pd.read_csv(P / "results/discovery_s3_comparators/comparator_sample_metadata.tsv", sep="\t")
meta = meta_all[meta_all.study == S]
assert len(meta), f"no metadata for {S}"
RAW = CMP / "raw" / S / "files"; EXP = CMP / "m03"; STG = EXP / "raw" / S / "files"


def stage():
    if STG.exists(): shutil.rmtree(STG)
    STG.mkdir(parents=True)
    (EXP / "meta").mkdir(parents=True, exist_ok=True)
    tmp = EXP / "meta" / f".meta_{S}.tmp"; meta_all.to_csv(tmp, sep="\t", index=False); os.replace(tmp, EXP / "meta/expansion_sample_metadata.tsv")
    if S == "GSE349751":
        import h5py
        agg = pd.read_csv(RAW / "GSE349751_aggregation.csv.gz")
        print(agg.to_string())
        lib2gsm = dict(zip(meta.title, meta.gsm))
        with h5py.File(RAW / "GSE349751_filtered_feature_bc_matrix.h5", "r") as f:
            m = f["matrix"]; shape = tuple(m["shape"][:])
            M = sp.csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=shape)       # genes x barcodes
            bc = np.array([x.decode() for x in m["barcodes"][:]]); fid = [x.decode() for x in m["features/id"][:]]; fnm = [x.decode() for x in m["features/name"][:]]
        suf = np.array([int(b.rsplit("-", 1)[1]) for b in bc])
        idcol = "library_id" if "library_id" in agg.columns else agg.columns[0]
        for k, lib in enumerate(agg[idcol].astype(str), start=1):
            if lib not in lib2gsm: print(f"  library {lib} (suffix {k}) not used"); continue
            g = lib2gsm[lib]; sel = np.where(suf == k)[0]
            with gzip.open(STG / f"{g}_matrix.mtx.gz", "wb") as fh: scipy.io.mmwrite(fh, M[:, sel])
            pd.DataFrame({0: fid, 1: fnm}).to_csv(STG / f"{g}_features.tsv.gz", sep="\t", header=False, index=False)
            pd.Series(bc[sel]).to_csv(STG / f"{g}_barcodes.tsv.gz", header=False, index=False)
            print(f"  {lib} -> {g}: {len(sel)} barcodes")
        return
    for g in meta.gsm:
        fs = [f for f in RAW.iterdir() if f.name.startswith(g + "_")]
        d = [f for f in fs if f.is_dir()]
        if d:                                                   # GSE332910: unpacked tarball, one sub-directory
            # member names vary between libraries (with or without a library prefix); macOS '._' resource files are ignored
            real = [p for p in d[0].rglob("*.gz") if not p.name.startswith("._")]
            for n in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
                hit = [p for p in real if p.name.endswith(n) or p.name.endswith(n.replace("features", "genes"))]
                assert len(hit) == 1, f"{g}: {n} -> {hit}"
                os.symlink(hit[0], STG / f"{g}_{n}")
        else:
            for f in fs:
                if re.search(r"(matrix\.mtx|features\.tsv|genes\.tsv|barcodes\.tsv)", f.name): os.symlink(f, STG / f.name)
    print(sorted(p.name for p in STG.iterdir()))


def run_m03():
    sys.path.insert(0, str(P / "analysis/upstream/expanded_8study"))
    import m03_study_pipeline as m03
    m03.EXP = EXP
    sys.argv = ["m03_study_pipeline.py", "--study", S]
    m03.main()


def run_clean():
    src = (P / "analysis/upstream/contamination_v4/01_cells.py").read_text()
    subs = [('ROOT/f"expansion/stage4_annot/{S}_annotated.h5ad"', f'Path("{EXP}/stage4_annot/{S}_annotated.h5ad")'),
            ('OUT = P/"results/contamination_v4"/S', 'OUT = P/"results/discovery_s3_comparators/contamination"/S')]
    for old, new in subs:
        assert src.count(old) == 1, f"substitution not unique: {old}"
        src = src.replace(old, new)
    sys.argv = ["01_cells.py", "--study", S]
    exec(compile(src, "contamination_v4/01_cells.py (paths redirected)", "exec"), {"__name__": "__main__"})


if a.step in ("all", "stage"): stage()
if a.step in ("all", "m03"): run_m03()
if a.step in ("all", "clean"): run_clean()
print(f"[{S}] 01_process DONE")
