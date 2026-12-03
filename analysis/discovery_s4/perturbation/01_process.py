#!/usr/bin/env python3
"""discovery_s4 / perturbation / 01: stage a single-cell perturbation dataset and run the UNCHANGED v4 study pipeline
(analysis/upstream/expanded_8study/m03_study_pipeline.py: two-stage QC, Leiden, marker-panel annotation with the Unknown gate, pseudobulk
>= 10 cells), with only the data root redirected (as in discovery_s3_comparators/01_process.py). Plan: stage4b X.
Usage (gpu-03, scanpy container): 01_process.py --study GSE328709|GSE175430"""
import argparse, os, shutil, sys, tarfile, re
from pathlib import Path
import pandas as pd
P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); ROOT = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/perturbation"))
ap = argparse.ArgumentParser(); ap.add_argument("--study", required=True); S = ap.parse_args().study
EXP = ROOT / "m03"; STG = EXP / "raw" / S / "files"; RAWX = ROOT / "raw" / S
meta_all = pd.read_csv(P / "results/discovery_s4/perturbation/perturbation_sample_metadata.tsv", sep="\t")
meta = meta_all[meta_all.study == S]
if STG.exists(): shutil.rmtree(STG)
STG.mkdir(parents=True); RAWX.mkdir(parents=True, exist_ok=True); (EXP / "meta").mkdir(parents=True, exist_ok=True)
meta_all[meta_all.study.isin(["GSE328709", "GSE175430"])].to_csv(EXP / "meta/expansion_sample_metadata.tsv", sep="\t", index=False)
with tarfile.open(ROOT / f"{S}_RAW.tar") as tf: tf.extractall(RAWX)
for g in meta.gsm:
    fs = [f for f in RAWX.iterdir() if f.name.startswith(g + "_")]
    h5 = [f for f in fs if f.name.endswith(".h5")]
    if h5:
        os.symlink(h5[0], STG / f"{g}_filtered.h5"); continue
    tg = [f for f in fs if f.name.endswith(".tar.gz")]
    assert len(tg) == 1, (g, fs)
    d = RAWX / g; d.mkdir(exist_ok=True)
    with tarfile.open(tg[0]) as t: t.extractall(d)
    real = [p for p in d.rglob("*.gz") if not p.name.startswith("._") and "filtered" in str(p)]
    if not real: real = [p for p in d.rglob("*.gz") if not p.name.startswith("._")]
    if not real:   # GSE175430: uncompressed matrix.mtx / genes.tsv / barcodes.tsv -> gzip copies (content unchanged)
        import gzip as _gz
        for n, src in (("matrix.mtx.gz", "matrix.mtx"), ("features.tsv.gz", "genes.tsv"), ("barcodes.tsv.gz", "barcodes.tsv")):
            hit = [p for p in d.rglob(src) if not p.name.startswith("._")]
            assert len(hit) == 1, (g, src, hit)
            with open(hit[0], "rb") as fi, _gz.open(STG / f"{g}_{n}", "wb") as fo: shutil.copyfileobj(fi, fo)
        continue
    for n in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
        hit = [p for p in real if p.name == n or p.name == n.replace("features", "genes")]
        assert len(hit) == 1, (g, n, hit)
        os.symlink(hit[0], STG / f"{g}_{n}")
print(sorted(p.name for p in STG.iterdir()))
sys.path.insert(0, str(P / "analysis/upstream/expanded_8study"))
import m03_study_pipeline as m03
m03.EXP = EXP; sys.argv = ["m03_study_pipeline.py", "--study", S]; m03.main()
print(f"[{S}] 01_process DONE")
