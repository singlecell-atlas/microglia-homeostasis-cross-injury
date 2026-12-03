#!/usr/bin/env python3
"""
discovery_s4 / cellstate / 03 — Q15 (plan A/Q15 and B): glial state occupancy over time. For each time-course study and time
point: per-animal reactive-high fraction (R > control q95), homeostatic-low fraction (H < control q5), mean H, and the Q12
decomposition, each vs the study's controls (own controls per time point for GSE180862); late − peak within study as a
two-group comparison of injured animals (all quantities reference the same control cells). Readings as in temporal/01.
"""
import os  # GLIA_* path variables (publication export)
import re, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4/cellstate"))
from common import P, two_group, ci
import importlib; cs = importlib.import_module("02_cellstate")

CELLS = f"{P}/results/discovery_s4/cellstate/cells"; OUT = f"{P}/results/discovery_s4/cellstate"
STUDIES = {  # study: (category, [time labels in order], control-matching rule)
    "GSE277487": ("TBI", ["6h", "D2", "D4"], "shared"), "GSE180862": ("TBI", ["24h", "7d"], "own"),
    "GSE271769": ("TBI", ["D1", "D7", "D28"], "shared"), "GSE332910": ("Ischaemia", ["0h", "24h", "7d", "14d"], "shared"),
    "GSE319066": ("Ischaemia", ["1d", "3d"], "shared"), "GSE226207": ("StabWound", ["3d", "5d"], "shared")}
Q = ["frac_Rhigh", "frac_Hlow", "Hbar", "within", "composition", "lowR_H"]
M = .5


def tp_of(d):
    return d.timepoint.astype(str)


rows, animals = [], []
for S, (cat, tps, rule) in STUDIES.items():
    d = pd.read_csv(f"{CELLS}/{S}.tsv.gz", sep="\t", index_col=0); d["injured"] = ~d.is_ctrl.astype(bool)
    if S == "GSE180862": d["unit"] = cs.fpi_unit(d)
    else: d["unit"] = d["sample"]
    for ct in ["Microglia", "Astrocyte"]:
        per_tp = {}
        for t in tps:
            if rule == "own": dd = d[(d.celltype == ct) & (d.timepoint == t)]
            else: dd = d[(d.celltype == ct) & (d.is_ctrl | (d.timepoint == t))]
            if dd.injured.sum() == 0: print(S, ct, t, "no injured cells"); continue
            A = cs.animal_table(cs.axes(dd, ct, "primary"))
            if A.empty or "total" not in A: continue
            per_tp[t] = A; animals.append(A.assign(study=S, cat=cat, celltype=ct, timepoint=t))
            for q in Q:
                e = two_group(A[A.injured][q], A[~A.injured][q]); lo, hi = ci(*e)
                rows.append(dict(study=S, cat=cat, celltype=ct, timepoint=t, quantity=q, est=e[0], lo=lo, hi=hi, n_inj=int(A.injured.sum()), n_ctl=int((~A.injured).sum())))
        # late − peak and late − first per quantity (injured animals; same control reference within study except GSE180862)
        R = pd.DataFrame([r for r in rows if r["study"] == S and r["celltype"] == ct])
        for q in Q:
            x = R[R.quantity == q].set_index("timepoint").reindex([t for t in tps if t in per_tp])
            if len(x) < 2: continue
            sig = [t for t in x.index if x.loc[t, "lo"] > 0 or x.loc[t, "hi"] < 0]
            late, first = x.index[-1], x.index[0]
            def ch(a, b):
                if rule == "own":  # independent controls: difference of effects with SE from the two two-group fits
                    ea = two_group(per_tp[a][per_tp[a].injured][q], per_tp[a][~per_tp[a].injured][q]); eb = two_group(per_tp[b][per_tp[b].injured][q], per_tp[b][~per_tp[b].injured][q])
                    return eb[0] - ea[0], np.sqrt(ea[1]**2 + eb[1]**2), min(ea[2], eb[2])
                return two_group(per_tp[b][per_tp[b].injured][q], per_tp[a][per_tp[a].injured][q])
            if not sig: rd, peak = "no response", ""
            else:
                peak = max(sig, key=lambda t: abs(x.loc[t, "est"])); sgn = np.sign(x.loc[peak, "est"]); llo, lhi = x.loc[late, "lo"], x.loc[late, "hi"]
                cf = ch(first, late); cflo, cfhi = ci(*cf)
                if x.loc[first, "lo"] >= -M and x.loc[first, "hi"] <= M and (llo > 0 or lhi < 0) and (cflo > 0 or cfhi < 0): rd = "delayed"
                elif peak == late: rd = "sustained (peak at latest)"
                else:
                    c = ch(peak, late); clo, chi = ci(*c); toward = (sgn > 0 and chi < 0) or (sgn < 0 and clo > 0)
                    if toward and llo >= -M and lhi <= M: rd = "recovered"
                    elif toward: rd = "partial recovery"
                    elif (sgn > 0 and llo > 0) or (sgn < 0 and lhi < 0): rd = "sustained"
                    else: rd = "unresolved"
            rows.append(dict(study=S, cat=cat, celltype=ct, timepoint="READING", quantity=q, reading=rd, peak_tp=peak))
T = pd.DataFrame(rows); T.to_csv(f"{OUT}/timecourse_states.tsv", sep="\t", index=False)
pd.concat(animals).to_csv(f"{OUT}/timecourse_states_animals.tsv.gz", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_rows", 300)
E = T[T.timepoint != "READING"].copy(); E["v"] = E.est.round(2).astype(str) + " [" + E.lo.round(2).astype(str) + "," + E.hi.round(2).astype(str) + "]"
print(E.pivot_table(index=["celltype", "quantity", "study"], columns="timepoint", values="v", aggfunc="first").to_string())
print(T[T.timepoint == "READING"][["study", "celltype", "quantity", "reading", "peak_tp"]].to_string(index=False))
