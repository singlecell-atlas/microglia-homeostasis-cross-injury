#!/usr/bin/env python3
"""discovery_s4 / proteomics / 02 (plan Addendum P, P3(i)): transcript-protein sign concordance. For each cell type, the v4
replicated responses (core_markers_v4/FINAL_markers_v4.tsv, with direction) whose protein is quantified in a bulk dataset's
primary contrast: fraction whose protein change has the transcript sign, against expression-matched non-replicated genes
(same decile of |4-laboratory mean transcript logFC|, the D80 matching rule; sign taken from that mean). Binomial test vs the
matched background rate."""
import os  # GLIA_* path variables (publication export)
import numpy as np, pandas as pd
from scipy import stats
P = os.environ.get("GLIA_REPO_ROOT", ".")
PR = pd.read_csv(f"{P}/results/discovery_s4/proteomics/protein_effects.tsv.gz", sep="\t"); PR = PR[PR.primary & PR.category.str.endswith("bulk")]
T = pd.read_csv(f"{P}/results/deg_v4/clean/lab_level.tsv.gz", sep="\t"); T = T[T.analysis == "primary"]
F = pd.read_csv(f"{P}/results/core_markers_v4/FINAL_markers_v4.tsv", sep="\t")[["celltype", "gene", "direction"]]
rows = []
for ct in ["Microglia", "Astrocyte", "Endothelial", "Oligodendrocyte"]:
    m = T[T.celltype == ct].groupby("gene").logFC.mean().rename("tx").to_frame()
    m["rep"] = m.index.isin(F[F.celltype == ct].gene); m["dec"] = pd.qcut(m.tx.abs().rank(method="first"), 10, labels=False)
    for ds, g in PR.groupby("dataset"):
        x = m.join(g.set_index("gene")[["est"]], how="inner").dropna()
        if x.empty: continue
        x["agree"] = np.sign(x.tx) == np.sign(x.est)
        r = x[x.rep]; b = x[~x.rep]
        if len(r) < 5: continue
        w = r.dec.value_counts(normalize=True); bg = sum(w[d] * b[b.dec == d].agree.mean() for d in w.index if (b.dec == d).any())
        k = int(r.agree.sum()); p = stats.binomtest(k, len(r), bg).pvalue
        rows.append(dict(celltype=ct, dataset=ds, n_replicated_with_protein=len(r), agree=k, frac_agree=k / len(r), matched_background=bg, binom_p=p,
                         spearman_rep=stats.spearmanr(r.tx, r.est)[0]))
R = pd.DataFrame(rows); R.to_csv(f"{P}/results/discovery_s4/proteomics/transcript_protein_concordance.tsv", sep="\t", index=False)
pd.set_option("display.width", 200); print(R.round(3).to_string(index=False))
