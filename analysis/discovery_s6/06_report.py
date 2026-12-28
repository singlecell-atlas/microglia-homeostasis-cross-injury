#!/usr/bin/env python3
"""Stage 6 (post-review, D90) report: writes results/discovery_s6/REPORT.md from the stage-6 result tables only.
No number is typed here; every value is formatted from a result file named in the same section. Robustness rule (fixed in
docs/analysis_plans/stage6_post_review_analysis_plan.md before any run): same sign in every specification and the ischemia CI
reading (excludes 0) unchanged."""
import os  # GLIA_* path variables (publication export)
from pathlib import Path
import pandas as pd
P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); R = P / "results/discovery_s6"
rd = lambda f: pd.read_csv(R / f, sep="\t")
def md(X):
    fm = lambda v: "" if pd.isna(v) else (f"{v:.3g}" if isinstance(v, float) else str(v)).replace("|", "/")
    return "\n".join(["| " + " | ".join(map(str, X.columns)) + " |", "|" + "---|" * len(X.columns)] + ["| " + " | ".join(fm(v) for v in row) + " |" for row in X.itertuples(index=False)])
f = lambda x: "NA" if pd.isna(x) else f"{x:.2f}"
ci = lambda r: f"{f(r['mean'])} ({f(r['lo'])} to {f(r['hi'])})"
out = []; w = out.append
w("# Stage 6 — post-review sensitivity, heterogeneity, score-meaning and reporting analyses (D90)\n")
w("All analyses here were designed **after** the direction of the primary effect was known (external review of GLIA-26-00670). "
  "Plan: `docs/analysis_plans/stage6_post_review_analysis_plan.md` (commit 8c690c1, before any run; deviations Dev-1, Dev-2 recorded there). "
  "Code: `analysis/discovery_s6/01-06`. The primary estimates are unchanged. Units: control-cell SD unless stated; "
  "category estimates are DerSimonian–Laird with Hartung–Knapp 95% CI over laboratories (TBI k = 4, ischemia k = 5).\n")
S = rd("s6_selfcheck_primary.tsv"); SC = rd("s6_C_selfcheck.tsv"); w("## 0. Self-checks\n")
w(f"- Generalized decomposition vs canonical laboratory within estimates (`s6_selfcheck_primary.tsv`, {len(S)} labs): maximum |difference| {(S.within_recomputed - S.within_canonical).abs().max():.3g}.")
w(f"- Score recomputed from raw counts vs canonical score (`s6_C_selfcheck.tsv`): cells joined = canonical in {int((SC.cells_canonical == SC.cells_joined).sum())}/{len(SC)} labs; maximum |H difference| {SC.max_abs_H_primary_diff.max():.3g}.\n")
C = rd("s6_category_summaries.tsv")
w("## 1. Families A/B — reactivity definition, binning and continuous adjustment (`s6_category_summaries.tsv`)\n")
w("| specification | TBI within | ischemia within | ischemia CI excludes 0 |\n|---|---|---|---|")
rob = []
for spec in C.spec.unique():
    t = C[(C.spec == spec) & (C.quantity == "within") & (C.cat == "TBI")]; i = C[(C.spec == spec) & (C.quantity == "within") & (C.cat == "Ischaemia")]
    if t.empty or i.empty: continue
    t, i = t.iloc[0], i.iloc[0]; ex = i.hi < 0; rob.append((spec, t["mean"] < 0, i["mean"] < 0, ex))
    w(f"| {spec} | {ci(t)} | {ci(i)} | {'yes' if ex else 'no'} |")
allneg = all(a and b for _, a, b, _ in rob); allex = all(e for *_, e in rob)
w(f"\nRule check: same (negative) sign in all {len(rob)} specifications for both categories: **{allneg}**; ischemia CI excludes 0 in all: **{allex}**. "
  "TBI CIs include 0 in every specification (as in the primary analysis).\n")
D = rd("s6_A3_diagnostics.tsv")
w("Continuous-adjustment diagnostics (`s6_A3_diagnostics.tsv`): fraction of injured cells inside the control 5-axis support "
  + ", ".join(f"{r.lab} {r.frac_inj_cells_in_control_support:.2f}" for r in D.itertuples())
  + f"; VIF range {D.filter(like='VIF').min().min():.2f}–{D.filter(like='VIF').max().max():.2f}; maximum |Spearman| among the five scores {D[['max_abs_spearman_ctl','max_abs_spearman_inj']].max().max():.2f}.\n")
B1 = rd("s6_B1_cells_per_animal_stratum.tsv"); num = B1.select_dtypes("number")
w(f"Cells per animal per stratum (`s6_B1_cells_per_animal_stratum.tsv`, {len(B1)} animal rows): see file; empty/sparse strata are reported there.\n")
O = rd("s6_B2_overlap.tsv"); T = rd("s6_B2_top_extent.tsv")
w("Top-stratum extent (`s6_B2_overlap.tsv`, `s6_B2_top_extent.tsv`): injured fraction in the open-ended top stratum "
  f"{O.frac_inj_cells_top.min():.2f}–{O.frac_inj_cells_top.max():.2f}; overlap coefficient {O.R_overlap_coefficient.min():.2f}–{O.R_overlap_coefficient.max():.2f}; "
  f"median Rz of injured top-stratum cells {T.median_Rz_top_inj.min():.1f}–{T.median_Rz_top_inj.max():.1f} vs control {T.median_Rz_top_ctl.min():.1f}–{T.median_Rz_top_ctl.max():.1f}; "
  f"injured top cells beyond the control maximum {T.frac_inj_top_beyond_ctl_max.min():.2f}–{T.frac_inj_top_beyond_ctl_max.max():.2f}.\n")
W = rd("s6_B4_worked_example.tsv"); s = W[W.stratum == "sum"].iloc[0]
w(f"Worked example (`s6_B4_worked_example.tsv`): total {s.total:.3f} = within {s.within_term:.3f} + composition {s.composition_term:.3f} + remainder {s.remainder:.3f}.\n")
Rm = rd("s6_B5_remainder.tsv"); w(f"Remainder (`s6_B5_remainder.tsv`): maximum |remainder| over laboratories {Rm.max_abs_remainder.max():.3f}; maximum identity error {Rm.max_abs_identity_error.max():.2g}.\n")
H = rd("s6_D1_heterogeneity.tsv"); L = rd("s6_D1_leave_one_lab_out.tsv")
w("## 2. Family D1 — heterogeneity and laboratory dependence (`s6_D1_heterogeneity.tsv`, `s6_D1_leave_one_lab_out.tsv`)\n")
w("| quantity | set | method | k | mean (95% CI) | tau2 | I2 | 95% PI | fixed effect |\n|---|---|---|---|---|---|---|---|---|")
for r in H.itertuples():
    if r.quantity not in ("within", "lowR_H"): continue
    w(f"| {r.quantity} | {r.set} | {r.method} | {r.k} | {f(r.mean)} ({f(r.lo)} to {f(r.hi)}) | {f(r.tau2)} | {f(r.I2)} | {f(r.pi_lo)} to {f(r.pi_hi)} | {f(r.fe_mean)} ({f(r.fe_lo)} to {f(r.fe_hi)}) |")
w("\nLeave-one-laboratory-out (DL, within):\n\n| set | left out | k | mean (95% CI) | CI includes 0 |\n|---|---|---|---|---|")
for r in L[(L.quantity == "within") & (L.method == "DL")].itertuples():
    w(f"| {r.set} | {r.left_out} | {r.k} | {f(r.mean)} ({f(r.lo)} to {f(r.hi)}) | {'yes' if r.lo <= 0 <= r.hi else 'no'} |")
w("")
CC = rd("s6_C_category_summaries.tsv")
w("## 3. Family C — what the homeostatic score measures (`s6_C_category_summaries.tsv`; Dev-1 for C7)\n")
w("| family | spec | quantity | TBI | ischemia |\n|---|---|---|---|---|")
for (fam, spec, q), g in CC[CC.quantity.isin(["within", "log2cpm", "log2umi_per_cell"])].groupby(["family", "spec", "quantity"], sort=False):
    t = g[g.cat == "TBI"]; i = g[g.cat == "Ischaemia"]
    w(f"| {fam} | {spec} | {q} | {ci(t.iloc[0]) if len(t) else 'NA'} | {ci(i.iloc[0]) if len(i) else 'NA'} |")
w("")
E3 = rd("s6_E3_sd_scale_and_detection.tsv")
w(f"## 4. E3 — scale of one control-cell SD (`s6_E3_sd_scale_and_detection.tsv`)\n\n1 control SD of H = {E3.ctrl_sd_H_natlog.min():.2f}–{E3.ctrl_sd_H_natlog.max():.2f} natural-log units "
  f"(fold {E3.fold_per_minus1SD.min():.2f}–{E3.fold_per_minus1SD.max():.2f} per −1 SD in the geometric mean of 1 + CP10k); implied fold for each laboratory's within estimate "
  + ", ".join(f"{r.lab} {r.implied_fold_geomean_1pCP10k:.2f}" for r in E3.itertuples()) + ". Descriptive only.\n")
D2 = rd("s6_D2_assay_boundary.tsv")
w("## 5. D2 — whole-cell vs single-nucleus (`s6_D2_assay_boundary.tsv`)\n\n| lab | assay | median UMI (control) | P2ry12 detection | mean detection (10 genes) | within (95% CI) |\n|---|---|---|---|---|---|")
for r in D2.itertuples(): w(f"| {r.lab} | {r.assay} | {r.median_umi_ctrl:.0f} | {r.det_ctrl_P2ry12:.2f} | {r.det_ctrl_mean10:.2f} | {f(r.within_est)} ({f(r.within_lo)} to {f(r.within_hi)}) |")
w("")
w("## 6. D3, E1, E2, E4 — dependency, dataset flow, prespecification, purity\n")
for fn, lab in [("s6_D3_dependency.tsv", "Dependency"), ("s6_E1_dataset_flow.tsv", "Dataset flow"), ("s6_E2_prespecification_status.tsv", "Prespecification"), ("s6_E4_purity_assumptions.tsv", "Purity assumptions")]:
    X = rd(fn); w(f"### {lab} (`{fn}`)\n"); w(md(X)); w("")
w("## 7. Reading\n")
w("- The within-stratum ischemia estimate keeps its sign and its CI excludes 0 under every reactivity definition, binning and continuous adjustment tested (rule met for families A/B). "
  "TBI CIs include 0 throughout.\n- Heterogeneity is high; 95% prediction intervals include 0 in both categories; the ischemia CI includes 0 when Hao or Li P is left out (laboratory-dependent).\n"
  "- Relative-expression scores agree; the captured-UMI-per-cell score does not (CIs include 0): the result concerns relative, not absolute, homeostatic transcript abundance.\n"
  "- Both single-nucleus datasets have lower detection and show no within-stratum shift; assay and injury cannot be separated with two datasets.\n"
  "- The sort-purity adjustment depends on the reference-gene assumption (exploratory).\n")
(R / "REPORT.md").write_text("\n".join(out)); print("wrote", R / "REPORT.md", len(out), "lines")
