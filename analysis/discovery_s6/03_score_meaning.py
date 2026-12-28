#!/usr/bin/env python3
"""discovery_s6 / 03 (D90 post-review plan, family C, D2 detection columns, E3; deviation Dev-1 for C7). POST-REVIEW SENSITIVITY.
Joins the family-C per-cell scores (results/discovery_s6/cells, from 01_alt_scores.py) to the canonical cells, units and primary R
strata (02_cellstate_sensitivity.load), and decomposes each alternative H with the primary strata. C7: per-gene animal-level
contrasts from the raw UMI of the same microglia (library-size CPM, mean UMI per cell, detection). E3: scale of 1 control-cell SD.
Outputs: results/discovery_s6/s6_C_*.tsv, s6_E3_sd_scale.tsv, s6_B2_top_extent.tsv"""
import os  # GLIA_* path variables (publication export)
import importlib.util, json, sys
import numpy as np, pandas as pd
P = os.environ.get("GLIA_REPO_ROOT", "."); sys.path.insert(0, f"{P}/analysis/discovery_s4")
from common import dl, two_group, ci
spec = importlib.util.spec_from_file_location("s602", f"{P}/analysis/discovery_s6/02_cellstate_sensitivity.py"); s6 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s6)
OUT = f"{P}/results/discovery_s6"; ALT = f"{OUT}/cells"
GENES10 = ["P2ry12", "Tmem119", "Cx3cr1", "Sall1", "Gpr34", "Siglech", "Csf1r", "Hexb", "P2ry13", "Fcrls"]
SCORES = ["H_primary", "H_nobg", "H_detbg", "H_genez", "H_frac", "H_absumi"]


def main():
    rows, c7, e3, top, check = [], [], [], [], []
    canon = pd.read_csv(f"{P}/results/discovery_s4/cellstate/cellstate_lab_effects.tsv", sep="\t")
    for lab, (cat, S) in s6.ALL.items():
        try: alt = pd.read_csv(f"{ALT}/{S}.tsv.gz", sep="\t", index_col=0); info = json.load(open(f"{ALT}/{S}.json"))
        except FileNotFoundError:
            rows.append(dict(family="C", spec="all", lab=lab, cat=cat, note="NOT RUN: family-C extraction missing")); continue
        _, d = s6.load(lab); n0 = len(d); d = d.join(alt, how="inner")
        check.append(dict(lab=lab, cells_canonical=n0, cells_joined=len(d), max_abs_H_primary_diff=float((d.H - d.H_primary).abs().max())))
        ctl = ~d.injured.values
        c = np.quantile(d.R.values[ctl], [.20, .40, .60, .80, .95]); k = pd.Series(np.searchsorted(c, d.R.values, side="right"), index=d.index)
        low = pd.Series(d.R.values < np.quantile(d.R.values[ctl], .40), index=d.index)
        for sc in SCORES + [f"g_{g}" for g in GENES10]:
            if sc not in d or d[sc].isna().all():
                rows.append(dict(family="C", spec=sc, lab=lab, cat=cat, quantity="within", note="NOT RUN: gene not detected in >=1% of microglia")); continue
            dd = d.copy(); dd["H"] = d[sc]
            A = s6.decomp(dd, k, 6, low)
            rows += s6.lab_rows(A, lab, cat, "C6_per_gene" if sc.startswith("g_") else "C_alt_score", sc)
        # C7 per-gene animal-level (Dev-1)
        d["lib"] = np.exp(d.log_lib)
        for g in GENES10 + ["humi"]:
            col = g if g == "humi" else f"u_{g}"
            if col not in d: continue
            a = d.groupby("unit").agg(injured=("injured", "first"), u=(col, "sum"), lib=("lib", "sum"), n=(col, "size"), det=(col, lambda x: (x > 0).mean()))
            a["log2cpm"] = np.log2((a.u + 0.5) / a.lib * 1e6); a["log2umi_per_cell"] = np.log2(a.u / a.n + 0.01)
            for q in ["log2cpm", "log2umi_per_cell", "det"]:
                e, s, df = two_group(a[a.injured][q], a[~a.injured][q]); lo, hi = ci(e, s, df)
                c7.append(dict(lab=lab, cat=cat, gene=g if g != "humi" else "homeostatic_program_sum", quantity=q, est=e, se=s, df=df, lo=lo, hi=hi,
                               ctl_mean=a[~a.injured][q].mean(), n_inj=int(a.injured.sum()), n_ctl=int((~a.injured).sum())))
        # E3 scale of one control-cell SD (descriptive)
        w = canon[(canon.lab == lab) & (canon.celltype == "Microglia") & (canon.variant == "primary") & (canon.quantity == "within")]
        west = w.est.iloc[0] if len(w) else np.nan
        sd = info["ctrl_sd_H_primary_resid_natlog"]; g10 = info["genes10"]
        e3.append(dict(lab=lab, cat=cat, ctrl_sd_H_natlog=sd, fold_per_minus1SD=float(np.exp(-sd)), within_est_SD=west, implied_fold_geomean_1pCP10k=float(np.exp(west * sd)) if np.isfinite(west) else np.nan,
                       P2ry12_ctrl_sd_log2cp10k=(g10.get("P2ry12") or {}).get("ctrl_sd_log2cp10k"), Tmem119_ctrl_sd_log2cp10k=(g10.get("Tmem119") or {}).get("ctrl_sd_log2cp10k"),
                       median_umi_ctrl=info["median_umi_ctrl"], median_genes_ctrl=info["median_genes_ctrl"], median_umi_inj=info["median_umi_inj"], median_genes_inj=info["median_genes_inj"],
                       **{f"det_ctrl_{g}": (g10.get(g) or {}).get("det_ctrl") for g in GENES10}, **{f"mean_umi_ctrl_{g}": (g10.get(g) or {}).get("mean_umi_ctrl") for g in GENES10}))
        # B2 extension (Dev-2): extent of the open-ended top stratum, R in control-SD units
        Rz = (d.R - d.R[ctl].mean()) / d.R[ctl].std(ddof=1); t = d.R.values > c[-1]
        top.append(dict(lab=lab, cat=cat, top_cut_Rz=float((c[-1] - d.R[ctl].mean()) / d.R[ctl].std(ddof=1)), median_Rz_top_ctl=float(Rz[ctl & t].median()),
                        median_Rz_top_inj=float(Rz[(~ctl) & t].median()), frac_inj_top_beyond_ctl_max=float((d.R.values[(~ctl) & t] > d.R.values[ctl].max()).mean())))
        print(lab, "done", flush=True)
    L = pd.DataFrame(rows); L.to_csv(f"{OUT}/s6_C_lab_effects.tsv", sep="\t", index=False, float_format="%.5g")
    C7 = pd.DataFrame(c7); C7.to_csv(f"{OUT}/s6_C7_per_gene_animal_level.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(e3).to_csv(f"{OUT}/s6_E3_sd_scale_and_detection.tsv", sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(top).to_csv(f"{OUT}/s6_B2_top_extent.tsv", sep="\t", index=False, float_format="%.4g")
    pd.DataFrame(check).to_csv(f"{OUT}/s6_C_selfcheck.tsv", sep="\t", index=False, float_format="%.6g")
    crow = []
    for (fam, sp_, q), g in L.dropna(subset=["est", "se"]).groupby(["family", "spec", "quantity"]):
        g = g[g.se > 0]
        for cat, sel in [("TBI", g.cat == "TBI"), ("Ischaemia", g.cat == "Ischaemia"), ("TBI_val", g.cat == "TBI_val")]:
            x = g[sel]
            if len(x) < 2: continue
            mu, lo, hi, p = dl(x.est.values, x.se.values)
            crow.append(dict(family=fam, spec=sp_, quantity=q, cat=cat, k=len(x), mean=mu, lo=lo, hi=hi, p=p, n_neg=int((x.est < 0).sum()), **{f"e_{l}": e for l, e in zip(x.lab, x.est)}))
    for (gene, q), g in C7.dropna(subset=["est", "se"]).groupby(["gene", "quantity"]):
        g = g[g.se > 0]
        for cat in ["TBI", "Ischaemia", "TBI_val"]:
            x = g[g.cat == cat]
            if len(x) < 2: continue
            mu, lo, hi, p = dl(x.est.values, x.se.values)
            crow.append(dict(family="C7_per_gene_animal_level", spec=gene, quantity=q, cat=cat, k=len(x), mean=mu, lo=lo, hi=hi, p=p, n_neg=int((x.est < 0).sum()), **{f"e_{l}": e for l, e in zip(x.lab, x.est)}))
    C = pd.DataFrame(crow); C.to_csv(f"{OUT}/s6_C_category_summaries.tsv", sep="\t", index=False, float_format="%.5g")
    pd.set_option("display.width", 250); pd.set_option("display.max_rows", 500)
    print(pd.DataFrame(check).to_string())
    print(C[(C.quantity.isin(["within", "log2cpm", "log2umi_per_cell"])) & C.cat.isin(["TBI", "Ischaemia"])][["family", "spec", "quantity", "cat", "k", "mean", "lo", "hi", "n_neg"]].round(2).to_string())


if __name__ == "__main__":
    main()
