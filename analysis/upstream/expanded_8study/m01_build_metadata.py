#!/usr/bin/env python3
"""
Expansion M01 — canonical sample metadata and ANALYSIS STRATUM definition.

Verified against the GEO GSM records, not the series abstracts. Four deposits do not
match their stated designs, and two structural problems recur:

 1. GSE247339's abstract promises sham at 24h/7d/21d; the deposited scRNA samples have
    SHAM ONLY AT 21d. No acute Control-vs-TBI contrast is possible there.
 2. GSE247339 GSM7887414 is titled "...T4,rep1" but characterised "treatment: TBI".
    Title and characteristics disagree -> dropped rather than guessed.
 3. GSE269748 and GSE271769 and GSE277487 each have ONE control group and TBI samples
    spanning several timepoints. Timepoint is therefore perfectly confounded with injury
    and CANNOT enter the design as a covariate. The fix is to make each timepoint its own
    stratum sharing the common control group, never to put timepoint in one model.
 4. GSE269748 contralateral libraries are "same mouse as ipsilateral replicate N" ->
    technical/paired, not independent biological replicates.

Stratum = study x injury-model x timepoint (x tissue/sex as covariates when estimable).
Replication is later counted ACROSS STUDIES and ACROSS LABS, never across two strata of
the same study, which would be pseudo-replication at the study level.

Baseline timepoints matter for the same reason: GSE160763 is a 7-DAY study, so its near
null result conflates n=2 with sampling the resolved phase.
"""
import os  # GLIA_* path variables (publication export)
import re
from pathlib import Path
import pandas as pd

ROOT = Path(os.environ.get("GLIA_DATA_ROOT", "data"))
MET = ROOT / "expansion/meta"

def parse(gse):
    """Return one row per GSM with characteristics as proper columns."""
    txt = (MET / f"{gse}_gsm.txt").read_text()
    rows = []
    for b in re.split(r"\^SAMPLE = ", txt)[1:]:
        acc = b.split("\n")[0].strip()
        ti = re.search(r"!Sample_title = (.*)", b)
        d = {"gsm": acc, "title": ti.group(1).strip() if ti else ""}
        for x in re.findall(r"!Sample_characteristics_ch1 = (.*)", b):
            if ": " in x:
                k, v = x.split(": ", 1)
                d[k.strip().lower().replace(" ", "_")] = v.strip()
        rows.append(d)
    return pd.DataFrame(rows).fillna("")

rows = []

# ------------------------------------------------------------------ GSE269748 (CEREBRI)
for _, r in parse("GSE269748").iterrows():
    t = r["title"].lower()
    tp = ("24h" if t.startswith("24 hour") else "7d" if t.startswith("7 day")
          else "6mo" if t.startswith("6 month") else "?")
    tr = r.get("treatment", "")
    model, inj = ("naive", "Control") if "Naive" in tr else \
                 ("rCHI", "TBI") if "Repetitive" in tr else \
                 ("CCI+HS", "TBI") if "HS" in tr else \
                 ("CCI", "TBI") if tr == "CCI" else ("?", "?")
    rows.append(dict(study="GSE269748", lab="Jha_Pitt", assay="scRNA", chem="10x_v3.1",
        gsm=r["gsm"], title=r["title"], injury=inj, model=model,
        tissue="cortex_hippocampus", side="contralateral" if "contralateral" in t else "ipsilateral",
        timepoint=tp, sex="female" if "female" in t else "male", age_wk="12-15",
        control_type="naive", pooled="no",
        paired_same_animal="yes" if "same mouse as" in t else "no", drug="none"))

# ------------------------------------------------------------------ GSE271769
for _, r in parse("GSE271769").iterrows():
    t = r["title"]
    m = re.search(r"day (\d+)", t)
    inj = "Control" if "No-TBI" in t else "TBI"
    rows.append(dict(study="GSE271769", lab="Ramchandran_MCW", assay="scRNA", chem="10x_fixed",
        gsm=r["gsm"], title=t, injury=inj,
        model="naive" if inj == "Control" else "closed_skull_CCI", tissue="cortex",
        side="ipsilateral", timepoint=("control" if inj == "Control" else f"D{m.group(1)}"),
        sex="male", age_wk="14", control_type="uninjured", pooled="no",
        paired_same_animal="no", drug="none"))

# ------------------------------------------------------------------ GSE277487
TPM = {"6 hours": "6h", "2 days": "D2", "4 days": "D4", "0": "control"}
for _, r in parse("GSE277487").iterrows():
    inj = "Control" if r.get("group", "").lower().startswith("control") else "TBI"
    rows.append(dict(study="GSE277487", lab="Ji_Petretto", assay="snRNA", chem="10x",
        gsm=r["gsm"], title=r["title"], injury=inj,
        model="naive" if inj == "Control" else "severe_CCI", tissue="cortex",
        side="ipsilateral", timepoint=TPM.get(r.get("time_after_tbi", ""), "?"),
        sex="male", age_wk="8", control_type="uninjured", pooled="no",
        paired_same_animal="no", drug="none"))

# ------------------------------------------------------------------ GSE247339
for _, r in parse("GSE247339").iterrows():
    tr = r.get("treatment", "")
    conflict = ("T4" in r["title"] and tr == "TBI") or ("TBI" in r["title"] and tr == "T4")
    inj = {"sham": "Control", "TBI": "TBI"}.get(tr, "T4_ARM")
    rows.append(dict(study="GSE247339", lab="Yang_UCLA", assay="scRNA", chem="10x",
        gsm=r["gsm"], title=r["title"],
        injury="METADATA_CONFLICT" if conflict else inj,
        model="naive" if inj == "Control" else "mild_TBI", tissue=r.get("tissue", "?"),
        side="ipsilateral", timepoint=r.get("time_point", "?"), sex="male", age_wk="10",
        control_type="sham", pooled="no", paired_same_animal="no",
        drug="T4" if tr == "T4" else "none"))

M = pd.DataFrame(rows)

# ---------------------------------------------------------------- eligibility
M["eligible"] = "yes"; M["exclude_reason"] = ""
def drop(mask, why):
    m = mask & (M.eligible == "yes")
    M.loc[m, "eligible"] = "no"; M.loc[m, "exclude_reason"] = why

drop(M.injury == "METADATA_CONFLICT", "title and characteristics disagree on treatment")
drop(M.drug == "T4", "drug arm (T4): not a Control vs TBI contrast")
drop(M.paired_same_animal == "yes", "same animal as another library: not an independent replicate")
drop(M.injury == "?", "injury status unresolved")
# GSE247339 has sham only at 21d
drop((M.study == "GSE247339") & (M.timepoint != "21d"),
     "no sham at this timepoint in the deposit")
# GSE269748 has naive only at 24h
drop((M.study == "GSE269748") & (M.timepoint != "24h"),
     "no contemporaneous naive control at this timepoint")

E = M[M.eligible == "yes"].copy()

# ---------------------------------------------------------------- strata
# One stratum per study x model x timepoint. Controls are shared within a study, so
# strata from the same study are NOT independent replication.
E["stratum"] = E.apply(lambda r: f"{r.study}|{'naive' if r.injury=='Control' else r.model}|"
                                 f"{r.timepoint}", axis=1)
def stratum_of(r):
    if r.injury == "Control": return None
    return f"{r.study}|{r.model}|{r.timepoint}"
strata = []
for st, g in E.groupby("study"):
    ctrl = g[g.injury == "Control"]
    for (model, tp), tg in g[g.injury == "TBI"].groupby(["model", "timepoint"]):
        # controls that are comparable: same study; for GSE269748 all naive are 24h
        c = ctrl
        covs = []
        for v in ("tissue", "sex"):
            if pd.concat([tg[v], c[v]]).nunique() > 1: covs.append(v)
        strata.append(dict(study=st, lab=g.lab.iloc[0], assay=g.assay.iloc[0],
            model=model, timepoint=tp, tissue="+".join(sorted(set(tg.tissue))),
            n_tbi=len(tg), n_ctrl=len(c), control_type=c.control_type.iloc[0],
            design="~ " + " + ".join(covs + ["injury"]),
            tbi_gsm=",".join(tg.gsm), ctrl_gsm=",".join(c.gsm)))
S = pd.DataFrame(strata)
# time window for cross-study, time-matched replication
def window(tp):
    return {"6h":"acute","24h":"acute","D1":"acute","D2":"acute",
            "D4":"subacute","7d":"subacute","D7":"subacute",
            "21d":"chronic","D28":"chronic","6mo":"chronic"}.get(tp,"?")
S["window"] = S.timepoint.map(window)

M.to_csv(MET/"expansion_sample_metadata.tsv", sep="\t", index=False)
S.to_csv(MET/"expansion_strata.tsv", sep="\t", index=False)

print("=== ANALYSIS STRATA (new mouse studies) ===")
print(S[["study","lab","assay","model","tissue","timepoint","window","n_tbi","n_ctrl",
         "control_type","design"]].to_string(index=False))
print("\n=== EXCLUDED SAMPLES ===")
X = M[M.eligible=="no"]
print(X.groupby(["study","exclude_reason"]).size().rename("n").reset_index().to_string(index=False))
print(f"\nparsed {len(M)} | eligible {len(E)} | excluded {len(X)} | strata {len(S)}")

# ---------------------------------------------------------------- baseline strata, same schema
pb = pd.read_csv(ROOT/"stage5/pseudobulk_meta.tsv", sep="\t")
b = pb.drop_duplicates("sample")
LAB = {"GSE101901":"Yang_UCLA","GSE160763":"Godbout_OSU","GSE180862":"Yang_UCLA",
       "GSE206940":"Lukens_UVA","GSE290150":"Dietrich_Miami"}
ASSAY = {"GSE101901":"scRNA","GSE160763":"scRNA","GSE180862":"scRNA",
         "GSE206940":"scRNA","GSE290150":"scRNA"}
TPN = {"24hours":"24h","7days":"7d"}
brows=[]
for st, g in b.groupby("study"):
    if st == "GSE206940": continue          # n=1/group, landscape only (baseline decision)
    g = g.assign(timepoint=g.timepoint.map(lambda x: TPN.get(x,x)))
    for tp, tg in g.groupby("timepoint"):
        t = tg[tg.injury=="TBI"]; c = tg[tg.injury=="Sham"]
        covs = ["tissue"] if tg.tissue.nunique()>1 else []
        brows.append(dict(study=st, lab=LAB[st], assay=ASSAY[st], model=tg.model.iloc[0],
            tissue="+".join(sorted(set(tg.tissue))), timepoint=tp, window=window(tp),
            n_tbi=len(t), n_ctrl=len(c), control_type="sham",
            design="~ "+" + ".join(covs+["injury"])))
B = pd.DataFrame(brows)
B.to_csv(MET/"baseline_strata.tsv", sep="\t", index=False)
print("\n=== BASELINE STRATA (re-expressed in the same stratum schema) ===")
print(B.to_string(index=False))

ALL = pd.concat([B.assign(cohort="baseline"), S.drop(columns=["tbi_gsm","ctrl_gsm"]).assign(cohort="expansion")])
ALL.to_csv(MET/"all_strata.tsv", sep="\t", index=False)
print("\n=== COMBINED: strata per time window ===")
print(ALL.groupby(["window","cohort"]).agg(strata=("study","size"),
      studies=("study","nunique"), labs=("lab","nunique")).to_string())
print(f"\nindependent labs overall: {ALL.lab.nunique()} -> {sorted(ALL.lab.unique())}")
