#!/usr/bin/env python3
"""Build a GMT of mouse GO Biological Process sets from the MGI GAF + go-basic.obo.
Sizes restricted to 15-500 genes: below 15 a set is dominated by single genes and gives
the tiny-category fold-enrichment artefact seen in the ORA; above 500 terms are too
generic to interpret."""
import gzip, sys
from collections import defaultdict

res, out, lo, hi = sys.argv[1], sys.argv[2], 15, 500
name, ns, obs = {}, {}, set()
cur = None
for line in open(f"{res}/go-basic.obo"):
    line = line.rstrip()
    if line == "[Term]": cur = {}
    elif cur is not None:
        if line.startswith("id: GO:"): cur["id"] = line[4:]
        elif line.startswith("name: "): cur["name"] = line[6:]
        elif line.startswith("namespace: "): cur["ns"] = line[11:]
        elif line.startswith("is_obsolete: true"): cur["o"] = 1
        elif line == "" and "id" in cur:
            if cur.get("o"): obs.add(cur["id"])
            else: name[cur["id"]] = cur.get("name", cur["id"]); ns[cur["id"]] = cur.get("ns", "")
            cur = None
t2g = defaultdict(set)
with gzip.open(f"{res}/mgi.gaf.gz", "rt", errors="replace") as fh:
    for line in fh:
        if line.startswith("!"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 15 or "NOT" in f[3] or f[4] in obs: continue
        if ns.get(f[4], "") != "biological_process": continue
        t2g[f[4]].add(f[2])
n = 0
with open(out, "w") as o:
    for t, gs in t2g.items():
        if lo <= len(gs) <= hi:
            o.write(f"{name.get(t,t)}\t{t}\t" + "\t".join(sorted(gs)) + "\n"); n += 1
print(f"  wrote {n} GO BP sets (size {lo}-{hi}) -> {out}")
