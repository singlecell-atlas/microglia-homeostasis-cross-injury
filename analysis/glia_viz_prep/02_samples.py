#!/usr/bin/env python3
"""
GLIA figure preparation / 02 — visualization-only sample-level exports (runs on gpu-03, where the data are).

(a) GSE225110 microglia RiboTag IP (Cx3cr1-CreER RiboTag; stroke vs sham, 4 h and 3 d): per-sample log2(CPM+1) of the 15
    microglial homeostatic genes and per-sample programme scores, using exactly the filtering, transformation and background
    rule of analysis/discovery_s4/translatome/01_bulk_programmes.py (functions copied verbatim). Read from the deposited
    GEO tar without extraction. Samples without expected_count are excluded as in the analysis.
(b) PXD055588 sorted microglia, tMCAO 24 h: per-animal ipsilateral and contralateral log2 abundance (median-centred,
    complete proteins) of the homeostatic proteins, exactly as in proteomics/03_pxd055588.py.
(c) GSE313407 Visium: copies of the deposited H&E hires images and scale factors for the two pre-selected sections
    (GSM9367525 CCI 2 d, the only 'clear' landmark in the primary 2 d set; GSM9367528 the first sham of the same experiment
    and day at the same image scale).
Outputs: results/glia_viz/{ribotag,proteomics,spatial}/
"""
import os  # GLIA_* path variables (publication export)
import re, io, gzip, json, tarfile, shutil, urllib.request
from pathlib import Path
import numpy as np, pandas as pd

P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); D = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4"))
O = P / "results/glia_viz"
pr = pd.read_csv(P / "analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
SETS = {r.programme: r.genes.split(",") for r in pr.itertuples() if not r.genes.startswith("PATTERN:")}; CUR = set(g for v in SETS.values() for g in v)
HOME = SETS["homeo_microglia"]; PROGS = ["homeo_microglia", "nfkb_cytokine", "ifn_type1", "dam_lipid", "mhc2_antigen"]


def gsm_meta(gse):   # verbatim from 01_bulk_programmes.py
    t = urllib.request.urlopen(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief").read().decode()
    rows = []
    for b in t.split("^SAMPLE = ")[1:]:
        r = {"gsm": b.split("\n")[0].strip(), "title": re.search(r"!Sample_title = (.*)", b).group(1)}
        for k, v in re.findall(r"!Sample_characteristics_ch1 = ([^:]+): (.*)", b): r[k.strip().lower()] = v.strip()
        rows.append(r)
    return pd.DataFrame(rows)


def scores(C, ctrl):   # verbatim from 01_bulk_programmes.py
    cpm = C / C.sum() * 1e6; keep = (cpm >= 1).sum(1) >= 3; L = np.log2(cpm[keep] + 1)
    cm = L[ctrl].mean(1); bins = pd.qcut(cm.rank(method="first"), 20, labels=False); pool = ~L.index.isin(CUR)
    bm = {b: L[pool & (bins.values == b)].mean() for b in range(20)}; out = {}
    for k, v in SETS.items():
        g = [x for x in v if x in L.index]
        if len(g) < 4: continue
        w = bins.loc[g].value_counts(normalize=True); out[k] = L.loc[g].mean() - sum(w[b] * bm[b] for b in w.index)
    return pd.DataFrame(out), L


def ribotag():
    out = O / "ribotag"; out.mkdir(parents=True, exist_ok=True)
    M = gsm_meta("GSE225110").set_index("gsm"); M.to_csv(out / "GSE225110_gsm_meta.tsv", sep="\t")
    cnt = {}
    with tarfile.open(D / "translatome/GSE225110_RAW.tar") as tf:
        for m in tf.getmembers():
            if not m.name.endswith(".genes.results.gz"): continue
            g = re.match(r"(GSM\d+)_", Path(m.name).name).group(1)
            t = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(m).read())), sep="\t")
            if "expected_count" not in t: continue
            s = t.gene_id.str.split("_", n=1).str[1]; cnt[g] = t.expected_count.groupby(s.values).sum()
    C = pd.DataFrame(cnt).fillna(0); M = M.loc[C.columns]
    gl, sl = [], []
    for tp in ["4 hours", "3 days"]:
        sel = M[(M["cell type"] == "Microglia") & (M.fraction == "IP") & (M.time == tp)]; ctl = sel.index[sel.treatment == "Sham"]
        S, L = scores(C[sel.index], ctl)
        for s in sel.index:
            for g in HOME:
                if g in L.index: gl.append(dict(gsm=s, time=tp, treatment=sel.treatment[s], sex=sel.sex[s], gene=g, log2cpm=L.loc[g, s]))
            for k in PROGS:
                if k in S: sl.append(dict(gsm=s, time=tp, treatment=sel.treatment[s], sex=sel.sex[s], programme=k, score=S.loc[s, k]))
    pd.DataFrame(gl).to_csv(out / "GSE225110_microglia_IP_homeostatic_genes_per_sample.tsv", sep="\t", index=False)
    pd.DataFrame(sl).to_csv(out / "GSE225110_microglia_IP_programmes_per_sample.tsv", sep="\t", index=False)
    return {"ribotag_samples": int(C.shape[1])}


def pxd055588():
    out = O / "proteomics"; out.mkdir(parents=True, exist_ok=True); d = D / "proteomics/PXD055588"
    key = pd.read_csv(d / "an/exp_design_input.tsv", sep="\t")
    X = pd.read_csv(d / "Protein_Level_Output_LFQ_Qty_MS1_MS2.tsv", sep="\t", low_memory=False)
    qc = {c: re.search(r"BrookeW_(S\d+(?:_\d+)?)\.raw\.PG\.Quantity", c).group(1) for c in X.columns if c.endswith("PG.Quantity") and "BrookeW_S" in c}
    lab2col = {l.split("BrookeW_")[1]: c for c, l in [(c, "BrookeW_" + s) for c, s in qc.items()]}
    cols = {r.label.split("BrookeW_")[1]: lab2col[r.label.split("BrookeW_")[1]] for r in key.itertuples()}
    L = np.log2(X[list(cols.values())].apply(pd.to_numeric, errors="coerce").replace(0, np.nan)); L.columns = list(cols.keys())
    L = L - L.median(); L.index = X["PG.Genes"].astype(str).str.split(";").str[0]; L = L.groupby(level=0).mean().dropna()
    key["s"] = key.label.str.split("BrookeW_").str[1]
    il = key[key.condition == "Isotype_IL"].set_index("replicate").s; cl = key[key.condition == "Isotype_CL"].set_index("replicate").s
    rows = []
    for r in il.index:
        if r not in cl.index: continue
        for g in HOME:
            if g in L.index: rows += [dict(animal=int(r), side="IL", gene=g, log2_abund=L.loc[g, il[r]]), dict(animal=int(r), side="CL", gene=g, log2_abund=L.loc[g, cl[r]])]
    pd.DataFrame(rows).to_csv(out / "PXD055588_homeostatic_proteins_per_animal.tsv", sep="\t", index=False)
    return {"pxd055588_complete_proteins": int(len(L)), "homeostatic_detected": sorted(set(r["gene"] for r in rows))}


def spatial():
    out = O / "spatial"; out.mkdir(parents=True, exist_ok=True); src = D / "spatial/GSE313407"; got = {}
    for g in ["GSM9367525", "GSM9367528"]:
        for f in src.glob(f"{g}_*"):
            if "tissue_hires_image" in f.name or "scalefactors" in f.name:
                tgt = out / f.name.replace(".gz", "")
                with (gzip.open(f) if f.suffix == ".gz" else open(f, "rb")) as a, open(tgt, "wb") as b: shutil.copyfileobj(a, b)
                got.setdefault(g, []).append(tgt.name)
    return {"spatial_files": got}


if __name__ == "__main__":
    log = {}; log.update(ribotag()); log.update(pxd055588()); log.update(spatial())
    (O / "log_02.json").write_text(json.dumps(log, indent=1)); print(json.dumps(log))
