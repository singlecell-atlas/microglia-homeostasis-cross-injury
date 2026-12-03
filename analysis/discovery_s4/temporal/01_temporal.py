#!/usr/bin/env python3
"""
discovery_s4 / temporal / 01 — persistence and recovery of programme responses (plan: docs/analysis_plans/stage4a_analysis_plan.md, B; Q17).
Per-time-point effects are the canonical D80 / Stage 2 effects (est, se, df vs the study's controls). The within-study
late − peak contrast uses the existing animal-level programme scores (no rescoring):
  * one jointly scored test containing all groups (Dong, Li P, Ninkovic): two-group comparison of the injured groups;
  * time points scored in separate tests with SHARED controls (GSE277487, GSE271769): each injured animal's score minus its
    test's control mean, then a two-group comparison of the injured groups (the shared control mean cancels);
  * separate tests with INDEPENDENT controls (GSE180862): difference of effects, SE = sqrt(se1^2 + se2^2), df = min.
Readings (margin ±0.5, the D80 similarity bound): recovered / partial recovery / sustained / delayed / unresolved / no response.
"""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, two_group, ci

OUT = f"{P}/results/discovery_s4/temporal"
import os; os.makedirs(OUT, exist_ok=True)
CTS = ["Microglia", "Astrocyte", "Endothelial", "Oligodendrocyte"]
M = .5
E2 = pd.read_csv(f"{P}/results/discovery_s2_programs/clean/effects_curated.tsv.gz", sep="\t")
E3 = pd.read_csv(f"{P}/results/discovery_s3_comparators/clean/effects_curated.tsv.gz", sep="\t")
S2 = pd.read_csv(f"{P}/results/discovery_s2_programs/clean/sample_scores_curated.tsv.gz", sep="\t")
S3 = pd.read_csv(f"{P}/results/discovery_s3_comparators/clean/sample_scores_curated.tsv.gz", sep="\t")
# study -> category, [(time label, hours, effects test, injured group label in the joint test or None)], mode, joint test
STUDIES = {
    "GSE277487": ("TBI", "Ji_Petretto (snRNA, severe CCI)", [("6h", 6, "GSE277487_severe_CCI_6h"), ("2d", 48, "GSE277487_severe_CCI_D2"), ("4d", 96, "GSE277487_severe_CCI_D4")], "shared", None),
    "GSE180862": ("TBI", "Yang_UCLA (FPI)", [("24h", 24, "GSE180862_FPI_24h"), ("7d", 168, "GSE180862_FPI_7d")], "independent", None),
    "GSE271769": ("TBI", "Ramchandran_MCW (closed-skull CCI)", [("1d", 24, "GSE271769_closed_skull_CCI_D1"), ("7d", 168, "GSE271769_closed_skull_CCI_D7"), ("28d", 672, "GSE271769_closed_skull_CCI_D28")], "shared", None),
    "GSE332910": ("Ischaemia", "Dong (snRNA, tMCAO/R)", [("0h", 0, "Dong_GSE332910_0h", "X0h"), ("24h", 24, "LAB_Dong_GSE332910", "X24h"), ("7d", 168, "Dong_GSE332910_7d", "X7d"), ("14d", 336, "Dong_GSE332910_14d", "X14d")], "joint", "LAB_Dong_GSE332910"),
    "GSE319066": ("Ischaemia", "Li P (tMCAO, BD Rhapsody)", [("1d", 24, "LAB_LiP_GSE319066", "X1d"), ("3d", 72, "LiP_GSE319066_3d", "X3d")], "joint", "LAB_LiP_GSE319066"),
    "GSE226207": ("StabWound", "Ninkovic (stab wound)", [("3d", 72, "LAB_Ninkovic_GSE226207", "X3d"), ("5d", 120, "Ninkovic_GSE226207_5d", "X5d")], "joint", "LAB_Ninkovic_GSE226207"),
}


def eff(test, ct, pg):
    E = E3 if test in set(E3.test) else E2
    r = E[(E.test == test) & (E.celltype == ct) & (E.programme == pg)]
    return (np.nan,) * 3 if r.empty else tuple(r[["est", "se", "df"]].iloc[0])


def scores_inj(test, ct, pg, grp=None):
    if grp is not None:
        s = S3[(S3.test == test) & (S3.celltype == ct) & (S3.programme == pg)]
        return s[s.group == grp].score.values, s[s.group.isin(["Control", "sham", "intact"])].score.values
    s = S2[(S2.test == test) & (S2.celltype == ct) & (S2.programme == pg)]
    return s[s.injury != "Control"].score.values, s[s.injury == "Control"].score.values


def change(study, mode, joint, a, b, ct, pg):
    """effect(b) - effect(a) between two time points (b later)."""
    if mode == "joint":
        xa, _ = scores_inj(joint, ct, pg, a[3]); xb, _ = scores_inj(joint, ct, pg, b[3]); return two_group(xb, xa)
    if mode == "shared":
        ia, ca = scores_inj(a[2], ct, pg); ib, cb = scores_inj(b[2], ct, pg)
        if len(ca) < 2 or len(cb) < 2: return (np.nan,) * 3
        return two_group(ib - cb.mean(), ia - ca.mean())
    ea, eb = eff(a[2], ct, pg), eff(b[2], ct, pg)
    return eb[0] - ea[0], np.sqrt(ea[1]**2 + eb[1]**2), min(ea[2], eb[2])


def reading(tps, effs, ch_late_peak, ch_late_first):
    sig = [i for i, (e, s, d) in enumerate(effs) if np.isfinite(s) and (ci(e, s, d)[0] > 0 or ci(e, s, d)[1] < 0)]
    if not sig: return "no response", None
    peak = max(sig, key=lambda i: abs(effs[i][0])); late = len(tps) - 1; sgn = np.sign(effs[peak][0])
    el, sl, dl_ = effs[late]; llo, lhi = ci(el, sl, dl_)
    f0 = effs[0]; flo, fhi = ci(*f0)
    if flo >= -M and fhi <= M and (llo > 0 or lhi < 0) and ch_late_first is not None:
        c, s, d = ch_late_first; lo, hi = ci(c, s, d)
        if lo > 0 or hi < 0: return "delayed", peak
    if peak == late: return "sustained (peak at latest)", peak
    c, s, d = ch_late_peak; lo, hi = ci(c, s, d)
    toward = (sgn > 0 and hi < 0) or (sgn < 0 and lo > 0)
    if toward and llo >= -M and lhi <= M: return "recovered", peak
    if toward: return "partial recovery", peak
    if (sgn > 0 and llo > 0) or (sgn < 0 and lhi < 0): return "sustained", peak
    return "unresolved", peak


rows = []
for st, (cat, lab, tps, mode, joint) in STUDIES.items():
    pgs = sorted(set(E3[E3.test == tps[0][2]].programme) | set(E2[E2.test == tps[0][2]].programme))
    for ct in CTS:
        for pg in pgs:
            effs = [eff(t[2], ct, pg) for t in tps]
            if all(not np.isfinite(e[0]) for e in effs): continue
            sig = [i for i, (e, s, d) in enumerate(effs) if np.isfinite(s) and (ci(e, s, d)[0] > 0 or ci(e, s, d)[1] < 0)]
            peak = max(sig, key=lambda i: abs(effs[i][0])) if sig else None
            late = len(tps) - 1
            clp = change(st, mode, joint, tps[peak], tps[late], ct, pg) if peak is not None and peak != late else None
            clf = change(st, mode, joint, tps[0], tps[late], ct, pg)
            rd, _ = reading(tps, effs, clp, clf)
            r = dict(study=st, cat=cat, lab=lab, celltype=ct, programme=pg, reading=rd, peak_tp=tps[peak][0] if peak is not None else "",
                     late_tp=tps[late][0])
            for t, (e, s, d) in zip(tps, effs):
                lo, hi = ci(e, s, d); r.update({f"eff_{t[0]}": e, f"lo_{t[0]}": lo, f"hi_{t[0]}": hi})
            if clp is not None: r.update(dict(late_minus_peak=clp[0], lmp_lo=ci(*clp)[0], lmp_hi=ci(*clp)[1]))
            r.update(dict(late_minus_first=clf[0], lmf_lo=ci(*clf)[0], lmf_hi=ci(*clf)[1]))
            rows.append(r)
T = pd.DataFrame(rows); T.to_csv(f"{OUT}/temporal_readings.tsv", sep="\t", index=False)
SEL = ["homeo_microglia", "homeo_astrocyte", "nfkb_cytokine", "ifn_type1", "mhc2_antigen", "dam_lipid", "reactive_astro_pan", "complement", "proliferation", "glycolysis", "lipid_handling"]
S = T[T.celltype.isin(["Microglia", "Astrocyte"])].groupby(["study", "celltype", "reading"]).size().unstack(fill_value=0)
S.to_csv(f"{OUT}/temporal_reading_counts.tsv", sep="\t")
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 400)
print(S.to_string())
x = T[T.programme.isin(SEL) & T.celltype.isin(["Microglia", "Astrocyte"])]
print(x[["study", "celltype", "programme", "reading", "peak_tp", "late_tp", "late_minus_peak", "lmp_lo", "lmp_hi"]].round(2).to_string(index=False))
