#!/usr/bin/env python3
"""
discovery_s4 / spatial / 02 — Visium analysis (plan: docs/analysis_plans/stage4b_analysis_plan.md, section S). Runs on gpu-03.
Per spot: log1p CP10k; background-relative programme scores (20 bins from sham-spot gene means; curated genes excluded);
residualised on log UMI (fit on sham spots) and standardised to sham spots. NNLS abundances from nnls_reference.tsv.gz.
Distance to the H&E lesion centre (lesion_landmarks.tsv; set before expression was read); sham pseudo-centre = mean
bounding-box-relative position of the injured centres of the same experiment and time point.
Writes spot tables per section and animal x band summaries; readings in 03_spatial_readings.py.
Usage: 02_spatial.py GSE313407 | GSE319409
"""
import os  # GLIA_* path variables (publication export)
import gzip, io, json, re, sys, tarfile
from pathlib import Path
import numpy as np, pandas as pd, scipy.io, scipy.sparse as sp
from scipy.optimize import nnls

P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); D = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/spatial"))
OUT = P / "results/discovery_s4/spatial"; S = sys.argv[1]
BANDS = [0, 500, 1000, 1500, 2500, np.inf]; BL = ["0-500", "500-1000", "1000-1500", "1500-2500", ">2500"]
PROGS = ["homeo_microglia", "dam_lipid", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "complement", "reactive_astro_pan", "homeo_astrocyte", "proliferation"]
NEUTRO = ["S100a8", "S100a9", "Retnlg", "Csf3r", "Mmp8"]
MINUMI = 500


def groups():
    if S == "GSE313407":
        t = pd.read_csv(OUT / "GSE313407_samples.tsv", sep="\t", header=None, names=["gsm", "title"])
        t["group"] = t.title.str.split(", ").str[-1]; t["animal"] = t.title.str.split(", ").str[1]
        t["injury"] = np.where(t.group.str.startswith("CCI"), "CCI", "Sham"); t["treat"] = t.group.str.split("_").str[1]
        t["day"] = t.group.str.split("_").str[2]; t["exp"] = np.where(t.treat == "None", "exp1", "exp2")
        return t
    soft = gzip.open(D / f"{S}_family.soft.gz", "rt").read().split("^SAMPLE = ")[1:]
    rows = []
    for b in soft:
        gsm = b.split("\n")[0].strip(); title = re.search(r"!Sample_title = (.*)", b).group(1)
        rows.append(dict(gsm=gsm, title=title, animal=gsm))
    t = pd.DataFrame(rows); tl = t.title.str.lower()
    t["injury"] = np.where(tl.str.contains("sham"), "Sham", "TBI"); t["treat"] = np.where(tl.str.contains("4-ap|4ap"), "4AP", "Veh")
    t["day"] = "7"; t["exp"] = "exp1"
    return t


def load_section(tf, members, gsm):
    mem = [m for m in members if m.name.startswith(gsm + "_")]
    def get(sfx):
        k = [m for m in mem if m.name.endswith(sfx)]
        assert len(k) == 1, (gsm, sfx, list(mem))
        return tf.extractfile(k[0]).read()
    X = scipy.io.mmread(io.BytesIO(gzip.decompress(get("matrix.mtx.gz")))).tocsc()               # genes x spots
    feats = pd.read_csv(io.BytesIO(gzip.decompress(get("features.tsv.gz"))), sep="\t", header=None)
    bcs = pd.read_csv(io.BytesIO(gzip.decompress(get("barcodes.tsv.gz"))), header=None)[0].values
    try: pos = pd.read_csv(io.BytesIO(gzip.decompress(get("tissue_positions_list.csv.gz"))), header=None)
    except AssertionError: pos = pd.read_csv(io.BytesIO(gzip.decompress(get("tissue_positions.csv.gz"))))
    pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
    sf = json.loads(gzip.decompress(get("scalefactors_json.json.gz")))
    from PIL import Image
    im = Image.open(io.BytesIO(gzip.decompress(get("tissue_hires_image.png.gz")))); hw, hh = im.size
    pos = pos.set_index("barcode").loc[bcs]
    keep = (pos.in_tissue.values == 1)
    X = X[:, keep]; pos = pos[keep]
    um = np.asarray(X.sum(0)).ravel(); k2 = um >= MINUMI
    return X[:, k2].T.tocsr(), feats[1].values, pos[k2], sf, (hw, hh)


def main():
    G = groups(); G.to_csv(OUT / f"{S}_groups.tsv", sep="\t", index=False)
    ref = pd.read_csv(OUT / "nnls_reference.tsv.gz", sep="\t", index_col=0)
    pr = pd.read_csv(P / "analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
    LM = pd.read_csv(OUT / "lesion_landmarks.tsv", sep="\t").set_index("gsm") if S == "GSE313407" else None
    tf = tarfile.open(D / f"{S}_RAW.tar"); members = tf.getmembers()
    secs = {}
    for gsm in G.gsm:
        X, genes, pos, sf, hwh = load_section(tf, members, gsm); secs[gsm] = (X, genes, pos, sf, hwh)
        print(gsm, X.shape, flush=True)
    # common gene space
    common = sorted(set.intersection(*[set(v[1]) for v in secs.values()]))
    gi = {g: i for i, g in enumerate(common)}
    def norm(X, genes):
        idx = pd.Series(np.arange(len(genes)), index=genes); idx = idx[~idx.index.duplicated()]
        Xc = X[:, idx.loc[common].values]; lib = np.asarray(X.sum(1)).ravel()
        N = sp.diags(1e4 / lib) @ Xc; L = N.copy(); L.data = np.log1p(L.data); return N.tocsr(), L.tocsr(), lib
    sets = {}
    for r in pr.itertuples():
        sets[r.programme] = [g for g in common if re.match(r.genes[8:], g)] if r.genes.startswith("PATTERN:") else [g for g in r.genes.split(",") if g in gi]
    sets["neutrophil_check"] = [g for g in NEUTRO if g in gi]
    curated = set(g for v in sets.values() for g in v)
    for exp in G.exp.unique():
        Ge = G[G.exp == exp]
        shams = Ge[Ge.injury == "Sham"].gsm.tolist() or G[(G.exp == "exp1") & (G.injury == "Sham")].gsm.tolist()
        # bins from sham spots of this experiment (exp2 has no shams: exp1 shams, as pre-specified)
        Ls = sp.vstack([norm(secs[g][0], secs[g][1])[1] for g in shams])
        cm = np.asarray(Ls.mean(0)).ravel(); det = np.asarray((Ls > 0).mean(0)).ravel() >= 0.01
        bins = np.full(len(common), -1); r = pd.Series(cm[det]).rank(method="first"); bins[det] = pd.qcut(r, 20, labels=False).values
        pool = det & ~np.isin(common, list(curated))
        refg = [g for g in ref.index if g in gi]; R = ref.loc[refg].values; R = R / R.sum(0)
        spots = []
        for gsm in Ge.gsm.tolist() + ([g for g in shams if g not in set(Ge.gsm)]):
            X, genes, pos, sf, (hw, hh) = secs[gsm]; N, L, lib = norm(X, genes)
            B = np.column_stack([np.asarray(L[:, np.where(pool & (bins == b))[0]].mean(1)).ravel() for b in range(20)])
            sc = {}
            for k, v in sets.items():
                ix = [gi[g] for g in v if det[gi[g]]]
                if len(ix) < (3 if k == "neutrophil_check" else 4): continue
                w = np.bincount(bins[ix], minlength=20) / len(ix)
                sc[k] = np.asarray(L[:, ix].mean(1)).ravel() - B @ w
            Nr = N[:, [gi[g] for g in refg]].toarray()
            ab = np.array([nnls(R, y)[0] for y in Nr]); ab = ab / np.maximum(ab.sum(1, keepdims=True), 1e-9)
            d = pd.DataFrame(sc); d["log_umi"] = np.log(lib)
            for j, t in enumerate(ref.columns): d[f"ab_{t}"] = ab[:, j]
            # coordinates in um
            um_per_px = 55.0 / sf["spot_diameter_fullres"]
            d["x_um"] = pos.pxl_col.values * um_per_px; d["y_um"] = pos.pxl_row.values * um_per_px
            fx0, fx1 = pos.pxl_col.min(), pos.pxl_col.max(); fy0, fy1 = pos.pxl_row.min(), pos.pxl_row.max()
            d["gsm"] = gsm; d["bbox"] = json.dumps([float(fx0), float(fx1), float(fy0), float(fy1)])
            if LM is not None and gsm in LM.index and LM.loc[gsm, "confidence"] in ("clear", "probable"):
                cx = LM.loc[gsm, "x_frac"] * hw / sf["tissue_hires_scalef"]; cy = LM.loc[gsm, "y_frac"] * hh / sf["tissue_hires_scalef"]
                d["cx_px"], d["cy_px"] = cx, cy; d["lesion_conf"] = LM.loc[gsm, "confidence"]
            else:
                d["cx_px"], d["cy_px"] = np.nan, np.nan; d["lesion_conf"] = LM.loc[gsm, "confidence"] if (LM is not None and gsm in LM.index) else "sham_or_na"
            d["px_x"] = pos.pxl_col.values; d["px_y"] = pos.pxl_row.values; d["um_per_px"] = um_per_px
            spots.append(d)
        SP = pd.concat(spots, ignore_index=True)
        SP = SP.merge(G[["gsm", "animal", "injury", "treat", "day", "exp"]], on="gsm", how="left")
        # sham pseudo-centre: mean bounding-box-relative injured centre, same experiment and day
        for day in SP.day.unique():
            inj = SP[(SP.day == day) & SP.cx_px.notna()].drop_duplicates("gsm")
            if inj.empty: continue
            rel = [((r.cx_px - json.loads(r.bbox)[0]) / (json.loads(r.bbox)[1] - json.loads(r.bbox)[0]), (r.cy_px - json.loads(r.bbox)[2]) / (json.loads(r.bbox)[3] - json.loads(r.bbox)[2])) for r in inj.itertuples()]
            rx, ry = np.mean(rel, axis=0)
            for gsm in SP[(SP.day == day) & (SP.injury == "Sham")].gsm.unique():
                bb = json.loads(SP[SP.gsm == gsm].bbox.iloc[0]); m = SP.gsm == gsm
                SP.loc[m, "cx_px"] = bb[0] + rx * (bb[1] - bb[0]); SP.loc[m, "cy_px"] = bb[2] + ry * (bb[3] - bb[2])
        SP["dist_um"] = np.hypot(SP.px_x - SP.cx_px, SP.px_y - SP.cy_px) * SP.um_per_px
        SP["band"] = pd.cut(SP.dist_um, BANDS, labels=BL, right=False)
        # residualise on log UMI (sham spots) and standardise to sham spots
        sh = SP.injury == "Sham"
        for k in [c for c in SP.columns if c in sets]:
            y = SP[k].values; Z = np.column_stack([np.ones(len(SP)), SP.log_umi.values])
            b, *_ = np.linalg.lstsq(Z[sh], y[sh], rcond=None); rr = y - Z @ b
            SP[k] = (rr - rr[sh].mean()) / rr[sh].std(ddof=1)
        SP.to_csv(OUT / f"{S}_{exp}_spots.tsv.gz", sep="\t", index=False, float_format="%.4f")
        print(S, exp, SP.shape, flush=True)


if __name__ == "__main__":
    main()
