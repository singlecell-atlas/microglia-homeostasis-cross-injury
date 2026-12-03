#!/usr/bin/env python3
"""GLIA review response (cross-family review finding 1): sensitivity analysis of the uncertainty of the cell-state decomposition.

Not a new primary analysis: the prespecified estimates (cellstate/02_cellstate.py) stay primary and unchanged. This script
re-estimates their uncertainty by an animal-level (cluster) bootstrap that repeats the whole reference construction in every
replicate: control and injured animals are resampled with replacement within group, the control-cell R percentiles (strata)
and the control reference (leave-one-out for controls, as in the primary code) are re-derived, and the within-stratum,
composition and total components and the least-reactive H are recomputed. Per laboratory: bootstrap SE and percentile 95%
interval of the injured - control difference. Per category: DerSimonian-Laird mean with Hartung-Knapp interval using the
bootstrap SEs (same combination rule as the primary analysis). Also reports the per-animal decomposition remainder
total - (within + composition). Inputs: canonical per-cell tables and units (cellstate/cells, 02_cellstate.units_primary/axes).
Outputs: results/glia_sensitivity/decomposition_bootstrap_{labs,categories,remainder}.tsv
Note: with 2-3 animals per group the bootstrap distribution is coarse (few distinct resamples); results are descriptive."""
import os  # GLIA_* path variables (publication export)
import importlib.util, json, sys
from pathlib import Path
import numpy as np, pandas as pd
P = Path(os.environ.get("GLIA_REPO_ROOT", ".")); OUT = P / "results/glia_sensitivity"; OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(P / "analysis/discovery_s4"))
spec = importlib.util.spec_from_file_location("cs02", P / "analysis/discovery_s4/cellstate/02_cellstate.py"); cs = importlib.util.module_from_spec(spec); spec.loader.exec_module(cs)
from common import dl
B = 2000; SEED = 1; QS = np.array(cs.QS); MINC = cs.MINC; MIN_STRATUM = cs.MIN_STRATUM


def animal_stats(Rs, Hs, cuts, hq=None):
    """per-animal p_k, mall_k, Hbar, lowR_H for lists of per-animal arrays."""
    P_, M_, Hb, L_ = [], [], [], []
    for R, H in zip(Rs, Hs):
        k = np.searchsorted(cuts, R, side="right"); n = np.bincount(k, minlength=6); s = np.bincount(k, weights=H, minlength=6)
        P_.append(n / len(R)); M_.append(np.where(n > 0, s / np.maximum(n, 1), np.nan)); Hb.append(H.mean())
        lo = k <= 1; L_.append(H[lo].mean() if lo.sum() >= MIN_STRATUM else np.nan)
    return np.array(P_), np.array(M_), np.array(Hb), np.array(L_)


def decompose(Rc, Hc, Ri, Hi):
    """Rc/Hc: lists of per-animal arrays (controls); Ri/Hi: injured. Returns per-animal within, composition, total, lowR_H."""
    cuts = np.quantile(np.concatenate(Rc), QS)
    pc, mc, hc, lc = animal_stats(Rc, Hc, cuts); pi, mi, hi, li = animal_stats(Ri, Hi, cuts)
    out = {}
    for grp, (pp, mm, hb, ll) in {"ctl": (pc, mc, hc, lc), "inj": (pi, mi, hi, li)}.items():
        W, C, T = [], [], []
        for j in range(len(pp)):
            ref = np.arange(len(pc)) != j if grp == "ctl" else np.ones(len(pc), bool)
            pk = pc[ref].mean(0); mk = np.nanmean(mc[ref], 0)
            T.append(hb[j] - hc[ref].mean()); C.append(np.nansum(pp[j] * mk) - np.nansum(pk * mk))
            W.append(np.nansum(np.where(pp[j] > 0, pp[j] * (mm[j] - mk), 0.0)))
        out[grp] = dict(within=np.array(W), composition=np.array(C), total=np.array(T), lowR_H=ll)
    return out


def contrast(o, q):
    a, b = o["inj"][q], o["ctl"][q]; a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    return a.mean() - b.mean() if len(a) and len(b) else np.nan


rows, rem = [], []
LAB = pd.read_csv(P / "results/discovery_s4/cellstate/cellstate_lab_effects.tsv", sep="\t")
for lab, (cat, S, _) in cs.LABS.items():
    d = pd.read_csv(P / f"results/discovery_s4/cellstate/cells/{S}.tsv.gz", sep="\t", index_col=0); d = d[d.celltype == "Microglia"]
    d = cs.units_primary(lab, d)
    if "injured" not in d: d["injured"] = ~d.is_ctrl.astype(bool)
    a = cs.axes(d, "Microglia", "primary"); g = a.groupby("unit"); keep = g.size()[g.size() >= MINC].index; a = a[a.unit.isin(keep)]
    inj = a.groupby("unit").injured.first(); U_c = list(inj[~inj].index); U_i = list(inj[inj].index)
    RR = {u: a.loc[a.unit == u, "R"].values for u in inj.index}; HH = {u: a.loc[a.unit == u, "H"].values for u in inj.index}
    o = decompose([RR[u] for u in U_c], [HH[u] for u in U_c], [RR[u] for u in U_i], [HH[u] for u in U_i])
    point = {q: contrast(o, q) for q in ["within", "composition", "total", "lowR_H"]}
    for grp in ("ctl", "inj"):
        r_ = o[grp]["total"] - (o[grp]["within"] + o[grp]["composition"]); rem.append(dict(lab=lab, group=grp, max_abs_remainder=float(np.nanmax(np.abs(r_)))))
    rng = np.random.default_rng(SEED); bs = {q: [] for q in point}
    for _ in range(B):
        sc = rng.choice(U_c, len(U_c), replace=True); si = rng.choice(U_i, len(U_i), replace=True)
        if len(set(sc)) < 2: continue   # leave-one-out reference needs >= 2 distinct controls
        ob = decompose([RR[u] for u in sc], [HH[u] for u in sc], [RR[u] for u in si], [HH[u] for u in si])
        for q in bs: bs[q].append(contrast(ob, q))
    for q, v in bs.items():
        v = np.array(v, float); v = v[~np.isnan(v)]
        prim = LAB[(LAB.lab == lab) & (LAB.celltype == "Microglia") & (LAB.variant == "primary") & (LAB.quantity == q)].iloc[0]
        rows.append(dict(lab=lab, cat=cat, quantity=q, n_inj=len(U_i), n_ctl=len(U_c), est=point[q], primary_est=prim.est, primary_se=prim.se, primary_lo=prim.lo, primary_hi=prim.hi,
                         boot_se=v.std(ddof=1), boot_lo=np.percentile(v, 2.5), boot_hi=np.percentile(v, 97.5), boot_reps=len(v),
                         distinct_resamples_ctl=int(min(B, len(U_c) ** len(U_c))), distinct_resamples_inj=int(min(B, len(U_i) ** len(U_i)))))
    print(lab, {q: round(point[q], 3) for q in point}, flush=True)
L = pd.DataFrame(rows); L.to_csv(OUT / "decomposition_bootstrap_labs.tsv", sep="\t", index=False)
pd.DataFrame(rem).to_csv(OUT / "decomposition_bootstrap_remainder.tsv", sep="\t", index=False)
crow = []
CM = pd.read_csv(P / "results/discovery_s4/cellstate/cellstate_category_meta.tsv", sep="\t"); CM = CM[(CM.celltype == "Microglia") & (CM.variant == "primary")]
for (cat, q), g in L.groupby(["cat", "quantity"]):
    if cat not in ("TBI", "Ischaemia"): continue
    g = g.dropna(subset=["boot_se"]); g = g[g.boot_se > 0]
    mu, lo, hi, p = dl(g.est.values, g.boot_se.values); pm = CM[(CM.cat == cat) & (CM.quantity == q)].iloc[0]
    crow.append(dict(cat=cat, quantity=q, k=len(g), mean=mu, lo_bootSE_HK=lo, hi_bootSE_HK=hi, primary_mean=pm["mean"], primary_lo=pm.lo, primary_hi=pm.hi))
C = pd.DataFrame(crow); C.to_csv(OUT / "decomposition_bootstrap_categories.tsv", sep="\t", index=False)
pd.set_option("display.width", 220); print(C.round(3).to_string(index=False)); print(pd.DataFrame(rem).groupby("lab").max_abs_remainder.max().round(4).to_string())
