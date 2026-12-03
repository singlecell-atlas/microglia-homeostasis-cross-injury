#!/usr/bin/env python3
"""
Expansion M09 — mouse<->human one-to-one ortholog map from the MGI homology report.

Gene-level cross-species comparison is only defensible for ONE-TO-ONE orthologs. Many-to-
one and one-to-many families (chemokines above all -- mouse Ccl2 vs human CCL2/CCL13, the
Cxcl/Gbp/Ifit clusters) cannot be compared gene-by-gene without choosing a representative,
and that choice drives the answer. They are kept in a separate table and excluded from the
gene-level concordance test, then handled only at pathway level.
"""
import os  # GLIA_* path variables (publication export)
import pandas as pd
from pathlib import Path
EXP = Path(os.path.join(os.environ.get("GLIA_DATA_ROOT", "data"), "expansion"))
R = EXP/"resources/HOM_MouseHumanSequence.rpt"
d = pd.read_csv(R, sep="\t", low_memory=False)
d.columns = [c.strip() for c in d.columns]
key = "DB Class Key"; org = "Common Organism Name"; sym = "Symbol"
d = d[[key, org, sym]].dropna()
mo = d[d[org].str.contains("mouse", case=False)].rename(columns={sym: "mouse"})
hu = d[d[org].str.contains("human", case=False)].rename(columns={sym: "human"})
cnt_m = mo.groupby(key).mouse.nunique(); cnt_h = hu.groupby(key).human.nunique()
one2one = set(cnt_m[cnt_m == 1].index) & set(cnt_h[cnt_h == 1].index)
m = mo[mo[key].isin(one2one)][[key, "mouse"]].drop_duplicates()
h = hu[hu[key].isin(one2one)][[key, "human"]].drop_duplicates()
O = m.merge(h, on=key)[["mouse", "human"]]
O.to_csv(EXP/"resources/ortholog_one2one.tsv", sep="\t", index=False)
# the non-1:1 families, recorded so their exclusion is auditable rather than silent
multi = mo[~mo[key].isin(one2one)].merge(hu[~hu[key].isin(one2one)], on=key)
multi.groupby(key).agg(mouse=("mouse", lambda s: ",".join(sorted(set(s)))),
                       human=("human", lambda s: ",".join(sorted(set(s))))) \
     .to_csv(EXP/"resources/ortholog_not_one2one.tsv", sep="\t")
print(f"homology classes: {d[key].nunique()}")
print(f"ONE-TO-ONE ortholog pairs: {len(O)}")
print(f"non-1:1 classes excluded from gene-level comparison: {multi[key].nunique()}")
print("\nspot check (markers of interest):")
for g in ["Cebpd","Ifitm3","S1pr3","Il1b","Ccl2","Cxcl10","Vim","Cd44","Osmr","Gfap",
          "Ldha","Pgk1","Pkm","Serpina3n","Lpl","Hexb","Sall1","Abca1"]:
    r = O[O.mouse == g]
    print(f"  {g:12s} -> {r.human.iloc[0] if len(r) else 'NOT 1:1 (excluded at gene level)'}")
