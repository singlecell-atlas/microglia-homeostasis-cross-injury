#!/usr/bin/env python3
"""discovery_s4 / human / 01 (plan stage4b Hu): GSE162955, human ischaemic stroke post mortem, infarct core vs paired
contralateral (6 donors, HTA 2.0). Authors' normalised series-matrix values (log2; the container cannot read HTA CEL files);
probes -> symbols via the GPL17586 gene_assignment field (mean per symbol); curated mouse programmes mapped with the established
one-to-one ortholog table (results/expanded_8study/human/ortholog_one2one.tsv). Background-relative scores (20 bins from the
contralateral means; curated genes excluded); paired donor-level t-test (infarct - contralateral). Bulk tissue: composition-
weighted, identity scores reported alongside. Runs on gpu-03."""
import os  # GLIA_* path variables (publication export)
import gzip, re, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "analysis/discovery_s4"))
from common import P, one_sample, ci
D = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "discovery_s4/human")); OUT = Path(P) / "results/discovery_s4/human"
lines = gzip.open(D / "GSE162955_series_matrix.txt.gz", "rt").read().split("\n")
titles = [l for l in lines if l.startswith("!Sample_title")][0].split("\t")[1:]; titles = [t.strip('"') for t in titles]
X = pd.read_csv(D / "GSE162955_series_matrix.txt.gz", sep="\t", comment="!", index_col=0); X.columns = titles
txt = open(D / "GPL17586_data.txt").read().split("\n"); b = txt.index("!platform_table_begin")
import io as _io
plat = pd.read_csv(_io.StringIO("\n".join(l for l in txt[b + 1:] if l and not l.startswith("!platform_table_end"))), sep="\t", usecols=["ID", "gene_assignment"], low_memory=False)
sym = plat.set_index("ID").gene_assignment.astype(str).str.split(" // ").str[1]
X["sym"] = X.index.map(sym); X = X[X.sym.notna() & (X.sym != "---")]
E = X.groupby("sym").mean(numeric_only=True)
orth = pd.read_csv(Path(P) / "results/expanded_8study/human/ortholog_one2one.tsv", sep="\t")
mcol = [c for c in orth.columns if "mouse" in c.lower()][0]; hcol = [c for c in orth.columns if "human" in c.lower()][0]
m2h = dict(zip(orth[mcol], orth[hcol]))
pr = pd.read_csv(Path(P) / "analysis/discovery_s2_programs/programmes_curated.tsv", sep="\t")
sets = {r.programme: [m2h[g] for g in r.genes.split(",") if g in m2h and m2h[g] in E.index] for r in pr.itertuples() if not r.genes.startswith("PATTERN:")}
donors = sorted(set(t.split("_")[0] for t in E.columns)); con = [f"{d}_contralateral" for d in donors]; inf = [f"{d}_infarct_core" for d in donors]
cur = set(g for v in sets.values() for g in v); cm = E[con].mean(1)
bins = pd.qcut(cm.rank(method="first"), 20, labels=False); pool = ~E.index.isin(cur)
bm = {b: E[pool & (bins.values == b)].mean() for b in range(20)}
rows = []
for k, v in sets.items():
    if len(v) < 4: continue
    w = bins.loc[v].value_counts(normalize=True); sc = E.loc[v].mean() - sum(w[b] * bm[b] for b in w.index)
    d = sc[inf].values - sc[con].values; e = one_sample(d); lo, hi = ci(*e)
    rows.append(dict(programme=k, n_genes=len(v), est=e[0], se=e[1], df=e[2], lo=lo, hi=hi, n_donors=len(d), n_donors_up=int((d > 0).sum())))
R = pd.DataFrame(rows).sort_values("est"); R.to_csv(OUT / "GSE162955_programme_effects.tsv", sep="\t", index=False)
pd.set_option("display.width", 200); print(R.round(2).to_string(index=False))
