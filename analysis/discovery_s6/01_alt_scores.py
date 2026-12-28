#!/usr/bin/env python3
"""discovery_s6 / 01 (D90 post-review plan docs/analysis_plans/stage6_post_review_analysis_plan.md, family C): alternative
microglial homeostatic scores from raw counts, for the same clean microglia and samples as discovery_s4/cellstate/01_cells.py
(whose functions are reused unchanged). POST-REVIEW SENSITIVITY: designed after the effect direction was known.
Per cell: H_primary (re-computed, to verify identity with the canonical table), C1 H_nobg, C2 H_detbg, C3 H_genez, C4 H_frac,
C5 H_absumi; C6 per-gene standardized log1p(CP10k) (g_<gene>) and raw UMI (u_<gene>) for ten principal homeostatic genes.
C1-C3 are residualized on log UMI and log genes (control-cell fit) and standardized to control cells, as primary; C4, C5 and
C6 are standardized to control cells only. Usage: 01_alt_scores.py --study GSE269748"""
import os  # GLIA_* path variables (publication export)
import argparse, importlib.util, json, re
import numpy as np, pandas as pd, scipy.sparse as sp, h5py
P = os.environ.get("GLIA_REPO_ROOT", ".")
spec = importlib.util.spec_from_file_location("c01", f"{P}/analysis/discovery_s4/cellstate/01_cells.py"); c01 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c01)
OUT = f"{P}/results/discovery_s6/cells"; NBIN = 20
GENES10 = ["P2ry12", "Tmem119", "Cx3cr1", "Sall1", "Gpr34", "Siglech", "Csf1r", "Hexb", "P2ry13", "Fcrls"]


def resid_std(y, Z, ctrl):
    beta, *_ = np.linalg.lstsq(Z[ctrl], y[ctrl], rcond=None); r = y - Z @ beta
    return (r - r[ctrl].mean()) / r[ctrl].std(ddof=1), float(r[ctrl].std(ddof=1))


def std(y, ctrl):
    return (y - y[ctrl].mean()) / y[ctrl].std(ddof=1)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--study", required=True); S = ap.parse_args().study
    if S in c01.PERT:
        h5 = c01.PERT_ROOT / f"{S}_annotated.h5ad"
        with h5py.File(h5, "r") as f0:
            fl = pd.DataFrame({"sample": c01.obs_col(f0, "gsm"), "celltype": c01.obs_col(f0, "celltype")}, index=c01.dec(f0["obs/_index"][:]))
        fl["dbl"] = False; fl["ambiguous"] = False
    elif S in c01.CMP:
        h5 = c01.CMP_ROOT / f"{S}_annotated.h5ad"; fl = pd.read_csv(f"{P}/results/discovery_s3_comparators/contamination/{S}/cell_flags.tsv.gz", sep="\t", index_col=0)
    elif S in c01.BASE:
        h5 = c01.TBI_ROOT / "stage4/annotated.h5ad"; fl = pd.read_csv(f"{P}/results/contamination_v4/{S}/cell_flags.tsv.gz", sep="\t", index_col=0)
    else:
        h5 = c01.TBI_ROOT / f"expansion/stage4_annot/{S}_annotated.h5ad"; fl = pd.read_csv(f"{P}/results/contamination_v4/{S}/cell_flags.tsv.gz", sep="\t", index_col=0)
    fl = fl[(~fl.dbl.astype(bool)) & (~fl.ambiguous.astype(bool)) & (fl.celltype == "Microglia")]
    grp = c01.sample_groups(S)
    pr = pd.read_csv(f"{P}/analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
    f = h5py.File(h5, "r"); cells = c01.dec(f["obs/_index"][:]); genes = c01.dec(f["var/_index"][:])
    pos = pd.Series(np.arange(len(cells)), index=cells)
    keep = fl.index[fl.index.isin(pos.index) & fl["sample"].astype(str).isin(list(grp))]
    rows = np.sort(pos[keep].values); cid = cells[rows]
    X = c01.read_rows(f["layers/counts"], rows); f.close()
    smp = fl.loc[cid, "sample"].astype(str).values; ctrl = np.array([grp[s][0] for s in smp])
    sets = {}
    for r in pr.itertuples():
        sets[r.programme] = [g for g in genes if re.match(r.genes[8:], g)] if r.genes.startswith("PATTERN:") else r.genes.split(",")
    curated = set(g for v in sets.values() for g in v) | set(c01.MAC_PANEL)
    lib = np.asarray(X.sum(1)).ravel(); ng = np.diff(X.indptr)
    N = sp.diags(1e4 / np.maximum(lib, 1)) @ X; N.data = np.log1p(N.data); N = N.tocsc()
    det = np.asarray((X > 0).sum(0)).ravel() >= 0.01 * len(cid); gi = np.where(det)[0]; gname = genes[gi]
    Ng = N[:, gi]; Xg = X.tocsc()[:, gi]
    cm = np.asarray(Ng[ctrl].mean(0)).ravel(); dfrac = np.asarray((Xg[ctrl] > 0).mean(0)).ravel()
    is_cur = np.isin(gname, list(curated)); g2i = {g: i for i, g in enumerate(gname)}
    hidx = [g2i[g] for g in sets["homeo_microglia"] if g in g2i]
    Z = np.column_stack([np.ones(len(cid)), np.log(np.maximum(lib, 1)), np.log(np.maximum(ng, 1))])
    def bg_score(binvec):
        B = np.zeros((len(cid), NBIN), np.float32)
        for b in range(NBIN):
            pg = np.where((binvec == b) & ~is_cur)[0]; B[:, b] = np.asarray(Ng[:, pg].mean(1)).ravel()
        w = np.bincount(binvec[hidx], minlength=NBIN) / len(hidx)
        return np.asarray(Ng[:, hidx].mean(1)).ravel() - B @ w
    bins_mean = pd.qcut(pd.Series(cm).rank(method="first"), NBIN, labels=False).values
    bins_det = pd.qcut(pd.Series(dfrac).rank(method="first"), NBIN, labels=False).values
    out = pd.DataFrame(index=cid); info = {"study": S, "cells": int(len(cid)), "control_cells": int(ctrl.sum()), "n_homeo_genes": len(hidx)}
    hp = bg_score(bins_mean); out["H_primary"], info["ctrl_sd_H_primary_resid_natlog"] = resid_std(hp, Z, ctrl)
    info["ctrl_sd_H_primary_unresid_natlog"] = float(hp[ctrl].std(ddof=1))
    out["H_nobg"], _ = resid_std(np.asarray(Ng[:, hidx].mean(1)).ravel(), Z, ctrl)
    out["H_detbg"], _ = resid_std(bg_score(bins_det), Z, ctrl)
    Hd = Ng[:, hidx].toarray(); mu = Hd[ctrl].mean(0); sd = Hd[ctrl].std(0, ddof=1); sd[sd == 0] = np.nan
    out["H_genez"], _ = resid_std(np.nanmean((Hd - mu) / sd, 1), Z, ctrl)
    humi = np.asarray(Xg[:, hidx].sum(1)).ravel()
    out["H_frac"] = std(np.log((humi + 0.5) / np.maximum(lib, 1)), ctrl); out["H_absumi"] = std(np.log1p(humi), ctrl)
    info["genes10"] = {}
    for g in GENES10:
        if g not in g2i: info["genes10"][g] = None; continue
        x = np.asarray(Ng[:, g2i[g]].todense()).ravel(); u = np.asarray(Xg[:, g2i[g]].todense()).ravel()
        out[f"g_{g}"] = std(x, ctrl) if x[ctrl].std() > 0 else np.nan; out[f"u_{g}"] = u.astype(int)
        info["genes10"][g] = dict(det_ctrl=float((u[ctrl] > 0).mean()), det_inj=float((u[~ctrl] > 0).mean()), mean_umi_ctrl=float(u[ctrl].mean()),
                                  ctrl_sd_log2cp10k=float((x[ctrl] / np.log(2)).std(ddof=1)), ctrl_mean_log2cp10k=float((x[ctrl] / np.log(2)).mean()))
    out["humi"] = humi.astype(int)
    info["median_umi_ctrl"] = float(np.median(lib[ctrl])); info["median_genes_ctrl"] = float(np.median(ng[ctrl]))
    info["median_umi_inj"] = float(np.median(lib[~ctrl])); info["median_genes_inj"] = float(np.median(ng[~ctrl]))
    out.to_csv(f"{OUT}/{S}.tsv.gz", sep="\t", float_format="%.4f"); json.dump(info, open(f"{OUT}/{S}.json", "w"), indent=1)
    print(f"[{S}] DONE {len(cid)} microglia", flush=True)


if __name__ == "__main__":
    main()
