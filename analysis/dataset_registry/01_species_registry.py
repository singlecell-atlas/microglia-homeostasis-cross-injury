#!/usr/bin/env python3
"""Integrity audit step 1: verify species, laboratory (contact / lab head), and linked publication of every dataset used,
directly from the repositories (GEO series text; PRIDE v3 project API; Zenodo/Figshare records). Writes
audit/repository_metadata.tsv. Network only (no data downloads)."""
import os  # GLIA_* path variables (publication export)
import json, re, time, urllib.request, csv, sys
OUT = os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "metadata/repository_metadata.tsv")
GSE = "GSE101901 GSE160763 GSE180862 GSE247339 GSE269748 GSE271769 GSE277487 GSE290150 GSE174574 GSE245386 GSE332910 GSE349751 GSE319066 GSE226207 GSE175430 GSE328709 GSE313407 GSE319409 GSE254161 GSE276182 GSE228309 GSE196121 GSE225110 GSE283556 GSE209552 GSE162955 GSE294775".split()
PXD = "PXD011418 PXD051093 PXD055505 PXD033628 PXD055588 PXD067584 PXD045168".split()
def get(u):
    for i in range(4):
        try: return urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "p0003-audit"}), timeout=60).read().decode("utf-8", "replace")
        except Exception as e: time.sleep(3 * (i + 1)); err = e
    return ""
rows = []
for g in GSE:
    t = get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={g}&targ=self&form=text&view=brief")
    f = lambda k: "; ".join(sorted(set(re.findall(rf"!Series_{k} = (.*)", t))))
    rows.append(dict(accession=g, repository="GEO", organism_taxid=f("platform_taxid") or f("sample_taxid"), title=f("title")[:200], contact=f("contact_name"),
                     institute=f("contact_institute"), pubmed=f("pubmed_id"), n_samples=len(re.findall(r"!Series_sample_id", t))))
    time.sleep(0.4)
for p in PXD:
    t = get(f"https://www.ebi.ac.uk/pride/ws/archive/v3/projects/{p}")
    try: d = json.loads(t)
    except Exception: d = {}
    org = "; ".join(o.get("name", "") for o in d.get("organisms", []))
    lab = "; ".join(f"{x.get('name','')} ({x.get('affiliation','')})" for x in d.get("labPIs", []))
    refs = "; ".join(str(r.get("doi") or r.get("pubmedID") or "") for r in d.get("references", []))
    rows.append(dict(accession=p, repository="PRIDE", organism_taxid=org, title=(d.get("title") or "")[:200], contact=lab, institute="", pubmed=refs, n_samples=""))
z = json.loads(get("https://zenodo.org/api/records/5590207") or "{}"); rows.append(dict(accession="zenodo:5590207", repository="Zenodo", organism_taxid="(description) rat", title=z.get("metadata", {}).get("title", ""),
            contact="; ".join(c.get("name", "") for c in z.get("metadata", {}).get("creators", [])), institute="; ".join(c.get("affiliation", "") or "" for c in z.get("metadata", {}).get("creators", [])), pubmed="", n_samples=""))
z = json.loads(get("https://zenodo.org/api/records/16737457") or "{}"); rows.append(dict(accession="zenodo:16737457", repository="Zenodo", organism_taxid="(description) " + ("mouse" if "mouse" in json.dumps(z).lower() or "mice" in json.dumps(z).lower() else "?"), title=z.get("metadata", {}).get("title", ""),
            contact="; ".join(c.get("name", "") for c in z.get("metadata", {}).get("creators", [])), institute="", pubmed="", n_samples=""))
f = json.loads(get("https://api.figshare.com/v2/articles/16952875") or "{}"); rows.append(dict(accession="figshare:16952875", repository="Figshare", organism_taxid="(paper) mouse", title=f.get("title", ""), contact="; ".join(a.get("full_name", "") for a in f.get("authors", [])), institute="", pubmed="10.3389/fncel.2022.820127", n_samples=""))
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rows)
for r in rows: print(r["accession"], "|", r["organism_taxid"], "|", r["contact"][:50], "|", r["institute"][:40], "|", r["pubmed"])
