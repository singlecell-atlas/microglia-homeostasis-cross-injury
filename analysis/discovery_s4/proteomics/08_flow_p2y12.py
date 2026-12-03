#!/usr/bin/env python3
"""discovery_s4 / proteomics / 08 (Addendum PT1 §1): rat CCI per-cell P2Y12 protein time course (Zenodo 5590207; Gottlieb et
al. 2022 Sci Rep). Channels mapped by $PnN names from each file's metadata text (PE-Cy7-A CD11b, APC-Cy7-A CD45, BV421-A
P2Y12, BV510-A viability dye, Alexa Fluor 647-A CD86 [panel M1] / RT1B [panel M2]). Gating exactly as the addendum; recorded
deviation: the 14 d files have no FSC-H, so no singlet gate at 14 d. Groups from file names: 'CCI n'/'CCi n' or a bare number
= CCI animal, 'sham n' = sham; side ipsi / contra ('conta'). Animal = (group, number); panels M1 and M2 averaged per animal.
Usage: 08_flow_p2y12.py <flow dir>"""
import re, sys, glob, os
import numpy as np, pandas as pd
from scipy import stats
from sklearn.mixture import GaussianMixture
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, two_group, ci, one_sample
SRC = sys.argv[1]; OUT = f"{P}/results/discovery_s4/stage4d"; CF = 150.0
TP = {"3_hours": "3h", "day_1": "1d", "2_days": "2d", "7_days": "7d", "14_days": "14d", "21_das2": "21d", "28_days": "28d"}
ORDER = ["3h", "1d", "2d", "7d", "14d", "21d", "28d"]


def load(csv):
    names = {}
    for line in open(csv[:-4] + ".txt", errors="replace"):
        m = re.match(r'"?\$P(\d+)N"?,"?([^"\n]+)"?', line.strip())
        if m: names[int(m.group(1))] = m.group(2).strip()
    X = pd.read_csv(csv); X.columns = [names[int(c[1:]) + 1] for c in X.columns]; return X


def parse(fn):
    b = os.path.basename(fn); panel = "M1" if b.startswith("M1") else "M2"
    s = b.split("cells_")[1].rsplit("_", 1)[0].strip(); side = "ipsi" if "ipsi" in s else "contra"
    num = re.findall(r"\d+", s)[0]; grp = "sham" if s.lower().startswith("sham") else "CCI"
    return panel, grp, side, num


rows = []
for d, tp in TP.items():
    files = sorted(glob.glob(f"{SRC}/{d}/*.csv"))
    meta = {f: parse(f) for f in files}; data = {}
    for f in files:
        X = load(f); fl = {k: np.arcsinh(X[k].values / CF) for k in ["PE-Cy7-A", "APC-Cy7-A", "BV421-A", "BV510-A", "Alexa Fluor 647-A"] if k in X}
        keep = np.ones(len(X), bool)
        if "FSC-H" in X and "FSC-A" in X:
            r = X["FSC-H"].values / np.maximum(X["FSC-A"].values, 1); keep &= np.abs(r / np.median(r) - 1) <= .2
        dye = fl["BV510-A"]; mad = np.median(np.abs(dye - np.median(dye))); keep &= dye <= np.median(dye) + 3 * mad
        data[f] = {k: v[keep] for k, v in fl.items()}
    for panel in ["M1", "M2"]:
        sh = [f for f in files if meta[f][0] == panel and meta[f][1] == "sham" and meta[f][2] == "ipsi"]
        if not sh: continue
        cd11 = np.concatenate([data[f]["PE-Cy7-A"] for f in sh]).reshape(-1, 1)
        gm = GaussianMixture(2, random_state=0).fit(cd11[np.random.default_rng(0).choice(len(cd11), min(len(cd11), 50000), replace=False)])
        hi = np.argmax(gm.means_.ravel()); grid = np.linspace(cd11.min(), cd11.max(), 2000).reshape(-1, 1)
        pr = gm.predict_proba(grid)[:, hi]; thr11 = float(grid[np.argmax(pr > .5)][0])
        pos = np.concatenate([data[f]["APC-Cy7-A"][data[f]["PE-Cy7-A"] > thr11] for f in sh]); thr45 = np.quantile(pos, .99)
        mg_sh = np.concatenate([data[f]["BV421-A"][(data[f]["PE-Cy7-A"] > thr11) & (data[f]["APC-Cy7-A"] <= thr45)] for f in sh]); p05 = np.quantile(mg_sh, .05)
        for f in files:
            if meta[f][0] != panel: continue
            x = data[f]; c11 = x["PE-Cy7-A"] > thr11; mg = c11 & (x["APC-Cy7-A"] <= thr45)
            rows.append(dict(tp=tp, panel=panel, group=meta[f][1], side=meta[f][2], animal=f"{meta[f][1]}{meta[f][3]}", n_events=len(x["BV421-A"]), n_cd11b=int(c11.sum()), n_mg=int(mg.sum()),
                             p2y12_med=np.median(x["BV421-A"][mg]) if mg.sum() >= 50 else np.nan, p2y12_low=float((x["BV421-A"][mg] < p05).mean()) if mg.sum() >= 50 else np.nan,
                             act_med=np.median(x["Alexa Fluor 647-A"][mg]) if mg.sum() >= 50 else np.nan, cd45hi_frac=float((x["APC-Cy7-A"][c11] > thr45).mean()) if c11.sum() >= 50 else np.nan,
                             thr_cd11b=thr11, thr_cd45=thr45, singlet_gate="FSC-H" in load(f).columns if False else None))
A = pd.DataFrame(rows); A.to_csv(f"{OUT}/flow_p2y12_per_sample.tsv", sep="\t", index=False, float_format="%.4f")
res = []
for tp in ORDER:
    a = A[A.tp == tp]
    if a.empty: continue
    pa = a.groupby(["group", "side", "animal"])[["p2y12_med", "p2y12_low", "cd45hi_frac"]].mean().reset_index()   # average panels
    for side in ["ipsi", "contra"]:
        x = pa[pa.side == side]
        for q in ["p2y12_med", "p2y12_low", "cd45hi_frac"]:
            e = two_group(x[x.group == "CCI"][q], x[x.group == "sham"][q]); lo, hi = ci(*e)
            r = dict(tp=tp, contrast=f"CCI_{side}_minus_sham_{side}", quantity=q, est=e[0], lo=lo, hi=hi, n_cci=int((x.group == "CCI").sum()), n_sham=int((x.group == "sham").sum()))
            if q == "p2y12_med": r["reading"] = "per-cell P2Y12 reduced" if hi < 0 else ("not reduced" if lo > -.25 else "inconclusive")
            res.append(r)
    for panel, lab in [("M1", "CD86"), ("M2", "RT1B_MHCII")]:
        x = a[(a.panel == panel) & (a.side == "ipsi")]; e = two_group(x[x.group == "CCI"].act_med, x[x.group == "sham"].act_med); lo, hi = ci(*e)
        res.append(dict(tp=tp, contrast="CCI_ipsi_minus_sham_ipsi", quantity=f"{lab}_med", est=e[0], lo=lo, hi=hi, n_cci=int((x.group == "CCI").sum()), n_sham=int((x.group == "sham").sum())))
    c = pa[pa.group == "CCI"].pivot_table(index="animal", columns="side", values="p2y12_med").dropna()
    if len(c) >= 2:
        e = one_sample(c.ipsi - c.contra); lo, hi = ci(*e); res.append(dict(tp=tp, contrast="CCI_ipsi_minus_contra_paired", quantity="p2y12_med", est=e[0], lo=lo, hi=hi, n_cci=len(c), n_sham=0))
R = pd.DataFrame(res); R.to_csv(f"{OUT}/flow_p2y12_contrasts.tsv", sep="\t", index=False, float_format="%.4f")
pc = R[(R.quantity == "cd45hi_frac") & (R.contrast == "CCI_ipsi_minus_sham_ipsi") & R.tp.isin(["1d", "2d", "7d"])]
print("positive control passed:", bool((pc.lo > 0).any()))
pd.set_option("display.width", 220); print(R.round(3).to_string(index=False)); print(A.groupby(["tp", "panel"])[["n_events", "n_mg"]].median())
