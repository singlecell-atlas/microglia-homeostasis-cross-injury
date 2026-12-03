#!/usr/bin/env python3
"""Integrity audit step 2: species and experimental-design audit table for every dataset used in the cross-injury manuscript.
Species are taken from the repository records (audit/repository_metadata.tsv, written by 01_species_registry.py); design
fields from the canonical project metadata and the analysis outputs (n = units actually analysed). Independence groups
merge datasets that share a producing laboratory or a cohort. Writes audit/species_design_audit.tsv and asserts that every
within-species statistical pool (meta-analyses) contains one species only."""
import os  # GLIA_* path variables (publication export)
import pandas as pd
A = os.path.join(os.environ.get("GLIA_REPO_ROOT", "."), "metadata")
rep = pd.read_csv(f"{A}/repository_metadata.tsv", sep="\t").set_index("accession")
def sp(acc):
    t = str(rep.loc[acc, "organism_taxid"]) if acc in rep.index else ""
    return "mouse" if ("10090" in t or "Mus musculus" in t or "mouse" in t) else "rat" if ("rat" in t.lower() or "Rattus" in t) else "human" if ("9606" in t or "Homo" in t) else "UNVERIFIED"
# accession, lab (producing group), independence_group, injury_category, model, age, region, technology, unit, n_injured, n_control, control, time, role, analyses
R = [
 ("GSE269748", "Jha (Pittsburgh)", "IG01", "TBI (focal)", "CCI; CCI+haemorrhagic shock", "adult", "cortex+hippocampus", "scRNA (10x)", "animal", 12, 10, "naive", "24 h", "discovery (TBI)", "v4 replication; Stage 2-4 programmes; cell state"),
 ("GSE277487", "Ji (China Pharmaceutical Univ.)", "IG02", "TBI (focal)", "severe CCI", "adult", "cortex", "snRNA", "animal", 6, 3, "sham", "6 h, 2 d (4 d secondary)", "discovery (TBI)", "v4 replication; programmes; cell state"),
 ("GSE290150", "Kerr/Dietrich (Miami)", "IG03", "TBI (focal)", "CCI", "adult", "cortex", "scRNA", "animal", 3, 3, "sham", "24 h", "discovery (TBI)", "v4 replication; programmes; cell state"),
 ("GSE180862", "Yang (UCLA)", "IG04", "TBI (diffuse/lateral)", "FPI", "adult", "cortex+hippocampus (summed per animal)", "scRNA", "animal", 3, 3, "sham", "24 h (7 d secondary)", "discovery (TBI)", "v4 replication; programmes; cell state; temporal"),
 ("GSE101901", "Yang (UCLA)", "IG04", "TBI (diffuse/lateral)", "FPI", "adult", "hippocampus", "scRNA", "animal", 3, 3, "sham", "24 h", "sensitivity only (v4)", "v4 sensitivity"),
 ("GSE247339", "Yang (UCLA)", "IG04", "TBI (mild)", "mild TBI", "adult", "cortex+hippocampus", "scRNA", "animal", 6, 6, "sham", "21 d", "secondary (v4)", "v4 secondary"),
 ("GSE160763", "Godbout (Ohio State)", "IG05", "TBI (diffuse)", "midline FPI", "adult", "cortex", "scRNA", "pool", 2, 2, "sham", "7 d", "secondary (v4)", "v4 secondary"),
 ("GSE271769", "Gupta/Ramchandran (MCW)", "IG06", "TBI (focal)", "closed-skull CCI", "adult", "cortex", "scRNA (probe-based)", "animal", 4, 4, "sham (day 1)", "1, 7, 28 d (4 per time)", "held-out directional check (v4); temporal", "temporal readings; cell-state time course"),
 ("GSE174574", "Zheng/Hao (Tianjin)", "IG07", "focal ischaemia", "MCAO", "adult", "brain (ischaemic)", "scRNA", "animal", 3, 3, "sham", "24 h", "held-out injury category", "D80 cross-injury; cell state"),
 ("GSE245386", "Lv (Nanchang)", "IG08", "focal ischaemia", "tMCAO 1 h", "adult", "hemisphere", "scRNA", "animal", 2, 3, "sham", "24 h", "held-out injury category", "D80; cell state"),
 ("GSE332910", "Zhang/Dong (Huazhong)", "IG09", "focal ischaemia", "tMCAO/R", "adult", "striatum", "snRNA", "animal", 3, 3, "sham", "24 h (0 h-14 d time course)", "held-out injury category", "D80; cell state; temporal"),
 ("GSE349751", "Lu/Zhang W (Naval Medical Univ.)", "IG10", "focal ischaemia", "dMCAO", "adult", "peri-infarct cortex", "scRNA", "pool of 10 mice", 3, 3, "sham (vehicle)", "3 d", "held-out injury category", "D80; cell state"),
 ("GSE319066", "Zhang/Li P (Renji)", "IG11", "focal ischaemia", "tMCAO", "adult", "brain", "scRNA (BD Rhapsody)", "animal", 2, 2, "sham", "1 d (3 d secondary)", "held-out injury category", "D80; cell state"),
 ("GSE226207", "Ninkovic (LMU Munich)", "IG12", "penetrating (stab wound)", "stab wound", "adult", "cortex", "scRNA", "animal", 2, 5, "intact", "3 d (5 d secondary)", "comparator (stab)", "D80; cell state"),
 ("GSE175430", "Hsieh/Eckalbar (UCSF)", "IG13", "TBI (focal)", "CCI; Ccr2-/- vs WT", "adult", "brain (CD45+)", "scRNA", "animal", 3, 3, "naive", "4 d", "held-out validation (WT); perturbation (KO)", "4d-CS validation; CCR2 perturbation"),
 ("GSE328709", "Newell/Chimenti (Iowa)", "IG14", "TBI (focal)", "TBI; microglial Ifnar1 KO vs WT", "adult", "forebrain (sorted microglia)", "scRNA", "animal", 4, 3, "uninjured", "7 d", "held-out validation (WT); perturbation (KO; control failed)", "4d-CS validation; IFNAR perturbation"),
 ("zenodo:16737457", "Dostalova/Valihrach (Prague)", "IG15", "focal ischaemia", "pMCAO", "adult", "ischaemic cortex", "scRNA + snRNA (live, fixed)", "animal", 2, 2, "sham", "7 d", "within-laboratory assay test", "Stage 3b assay"),
 ("GSE313407", "Doughty (USU)", "IG16", "TBI (focal)", "CCI (+ GR1 depletion experiment)", "adult", "hemisphere section", "Visium", "animal", 2, 3, "sham", "2 d, 7 d", "spatial (exp 1 + within-lab replication)", "spatial S1-S7"),
 ("GSE319409", "Armstrong (USU)", "IG16", "TBI (diffuse)", "closed-head impact", "adult", "section", "Visium", "animal", 6, 6, "sham", "7 d", "spatial (diffuse comparator; same institution as GSE313407)", "spatial S6"),
 ("GSE254161", "Ewing-Crystal/Molofsky (UCSF)", "IG17", "focal ischaemia", "photothrombosis", "adult", "cortex section", "Visium", "animal", 1, 1, "uninjured 'rest' section", "2 d (1), 7 d (2), 21 d (2)", "spatial, descriptive only", "4d-SP"),
 ("GSE276182", "Baumann (Ulm)", "IG18", "TBI (closed head)", "CHI; astrocyte IKK2 GoF/LoF", "adult", "sorted astrocytes (ACSA-2)", "bulk RNA-seq", "animal", 4, 5, "sham", "3 d", "perturbation", "IKK2 (GoF control passed; LoF failed)"),
 ("GSE228309", "Tegeder (Frankfurt)", "IG19", "TBI (focal)", "CCI; PLX3397, anakinra", "adult", "cortex", "bulk RNA-seq", "animal", 5, 4, "sham", "5 d", "perturbation", "PLX3397 (control passed); anakinra (failed)"),
 ("GSE196121", "Tegeder (Frankfurt)", "IG19", "TBI (focal)", "CCI after transient PLX3397 (repopulation)", "adult", "cortex", "bulk RNA-seq", "animal", 10, 10, "vehicle CCI", "30 d", "perturbation (same lab as GSE228309)", "repopulation"),
 ("GSE225110", "Buckwalter (Stanford)", "IG20", "focal ischaemia", "distal MCAO (stroke) vs sham; Cx3cr1-CreER / astrocyte RiboTag", "adult", "brain", "RiboTag IP RNA-seq", "animal", 10, 10, "sham", "4 h, 3 d", "orthogonal (in vivo translatome)", "TR1"),
 ("GSE283556", "Rosi (Altos Labs)", "IG21", "TBI (focal)", "CCI", "adult", "whole brain (sorted microglia)", "bulk RNA-seq", "animal", 12, 12, "sham", "8 months", "temporal (chronic)", "4d-TE"),
 ("PXD011418", "Salzet (Inserm U1192, Lille)", "IG22", "TBI (closed head)", "CHI", "adult", "ipsilateral cortex", "bulk proteomics", "animal", 3, 3, "sham", "48 h", "protein (bulk)", "Addendum P"),
 ("PXD051093", "Fan (UT Health San Antonio)", "IG23", "TBI (focal)", "CCI", "adult", "hippocampus", "bulk proteomics", "animal", 3, 3, "sham", "1 d, 7 d", "protein (bulk)", "Addendum P"),
 ("PXD055505", "Deng (Chengdu)", "IG24", "focal ischaemia", "MCAO", "adult", "brain", "bulk proteomics", "animal", 5, 5, "sham", "24 h", "protein (bulk)", "Addendum P"),
 ("PXD033628", "Wilson (Tasmania)", "IG25", "TBI (diffuse)", "midline FPI", "adult", "brain (sorted microglia)", "proteomics (sorted)", "animal", 12, 12, "naive", "3 d (7 d: 8 v 12; 28 d: 7 v 12; both sexes)", "protein (sorted microglia)", "Addendum P; TP"),
 ("PXD055588", "Wong (Monash)", "IG26", "focal ischaemia", "tMCAO", "adult", "ipsilateral vs contralateral hemisphere (sorted microglia)", "proteomics (sorted)", "animal (paired hemispheres)", 6, 6, "contralateral", "24 h", "protein (sorted microglia)", "4c-2; TP"),
 ("PXD067584", "Stevens/Patel (USF)", "IG27", "TBI (focal)", "CCI (vehicle arm; EV arm not used)", "adult (3, 15, 20 months)", "ipsilateral (isolated microglia, astrocytes)", "proteomics (isolated cells)", "animal", 5, 5, "sham", "30 d", "protein (late)", "PX1"),
 ("PXD045168", "Baud (Inserm/Geneva)", "IG28", "neonatal hypoxia-ischaemia", "Rice-Vannucci HI, P10", "neonatal", "hemisphere (CD11b/c microglia)", "proteomics (sorted)", "animal", 5, 5, "sham", "72 h", "protein (secondary; different developmental stage and species)", "PX1"),
 ("zenodo:5590207", "Gottlieb/Cox (UTHealth Houston)", "IG29", "TBI (focal)", "CCI", "adult", "ipsilateral/contralateral hemisphere", "flow cytometry", "animal", 3, 3, "sham", "3 h-28 d (28 d: 4 v 2)", "cross-species protein corroboration", "PT1 §1"),
 ("figshare:16952875", "Mercurio/Fumagalli (Milan)", "IG30", "TBI (focal)", "CCI", "adult", "perilesional cortex", "immunofluorescence; western blot", "animal (WB); cell (IF)", 4, 4, "sham", "4 d, 7 d", "protein histology (IF descriptive)", "PT1 §4"),
 ("GSE209552", "Jakobsson/Garza (Lund)", "IG31", "TBI (human)", "human TBI", "adult", "cortex (surgical/post-mortem)", "snRNA", "donor", None, None, "control donors", "acute/subacute", "human (v4; exploratory)", "v4 human comparison"),
 ("GSE162955", "Ramiro (Vall d'Hebron)", "IG32", "ischaemic stroke (human)", "human infarct", "adult", "infarct core vs contralateral", "microarray", "donor (paired)", 6, 6, "contralateral", "post-mortem", "human (uninformative)", "Stage 4b human"),
 ("GSE294775", "Rosi (Altos Labs)", "IG21", "TBI (human, chronic)", "human chronic TBI", "adult", "orbitofrontal cortex", "snRNA", "donor", 6, 7, "control donors", "chronic", "human (inconclusive)", "PT1 §3"),
]
cols = ["accession", "producing_lab", "independence_group", "injury_category", "model", "age", "region", "technology", "unit", "n_injured_analysed", "n_control_analysed", "control", "time", "role", "analyses"]
T = pd.DataFrame(R, columns=cols)
T.insert(1, "species", [sp(a) for a in T.accession])
T.insert(2, "species_source", ["repository record" if a in rep.index else "missing" for a in T.accession])
T["publication_pmid_or_doi"] = [rep.loc[a, "pubmed"] if a in rep.index else "" for a in T.accession]
T.to_csv(f"{A}/species_design_audit.tsv", sep="\t", index=False)
# assertions: within-species statistical pools
pools = {"v4/Stage2 TBI meta (4 labs)": ["GSE269748", "GSE277487", "GSE290150", "GSE180862"],
         "D80 ischaemia meta (5 labs)": ["GSE174574", "GSE245386", "GSE332910", "GSE349751", "GSE319066"],
         "cell-state held-out FE (2 labs)": ["GSE175430", "GSE328709"],
         "TP transcript-protein (mouse only)": ["PXD055588", "PXD033628", "GSE174574", "GSE245386", "GSE332910", "GSE349751", "GSE319066", "GSE269748", "GSE277487", "GSE290150", "GSE180862"]}
s = dict(zip(T.accession, T.species)); out = []
for k, v in pools.items():
    spp = sorted(set(s[a] for a in v)); out.append(dict(pool=k, species=",".join(spp), single_species=len(spp) == 1)); assert len(spp) == 1, (k, spp)
pd.DataFrame(out).to_csv(f"{A}/species_pool_check.tsv", sep="\t", index=False)
print(T.groupby("species").size()); print(pd.DataFrame(out)); print("independence groups:", T.independence_group.nunique(), "datasets:", len(T))
print(T[T.species == "UNVERIFIED"])
