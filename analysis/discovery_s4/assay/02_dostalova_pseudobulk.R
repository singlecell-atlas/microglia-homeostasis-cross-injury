#!/usr/bin/env Rscript
# discovery_s4 / assay / 02 (plan stage4b C2): Dostalova et al. 2026 (Zenodo 16737457), pMCAO 7 d vs sham, CD11b+ live cells,
# live nuclei and fixed nuclei (Smart-seq3xpress, zUMIs). Microglia (authors' Cell_types_all_abbr == "MG") summed per mouse x
# preparation. Counting: intron+exon UMIs ("inex", primary) and exon-only UMIs (sensitivity). NOTE (metadata check): live cells and
# nuclei come from differently labelled mice (cells: 17, 19 MCAO; 6, 7 sham; nuclei: MCAO_D7_2/3, SHAM_D7_1/2), i.e. same
# laboratory and protocol but not the same animals.
suppressPackageStartupMessages({library(Matrix); library(data.table)})
D <- file.path(Sys.getenv("GLIA_DATA_ROOT", "data"), "discovery_s4/assay/x/01_main_experiment")
m <- fread(file.path(D, "1DP_00_seurat_all_cells_metadata_for_subset_mg.csv")); setnames(m, 1, "bc"); m <- m[Cell_types_all_abbr == "MG"]
g <- fread(file.path(D, "Smartseq3xpress.gene_names.txt")); setnames(g, 1:2, c("id", "name"))
x <- readRDS(file.path(D, "Smartseq3xpress.dgecounts.rds"))
for (feat in c("inex", "exon")) {
  M <- x$umicount[[feat]]$all; M <- M[, intersect(colnames(M), m$bc)]
  mm <- m[match(colnames(M), bc)]; key <- paste(mm$Cond_preparation, mm$Cond_SHAMvsMCAO, mm$Mouse, sep = "|")
  agg <- sapply(split(seq_along(key), key), function(i) Matrix::rowSums(M[, i, drop = FALSE]))
  rownames(agg) <- g$name[match(rownames(M), g$id)]; agg <- agg[!is.na(rownames(agg)), ]
  agg <- rowsum(agg, rownames(agg))
  fwrite(data.table(gene = rownames(agg), agg), file.path(dirname(D), paste0("pb_mg_", feat, ".tsv.gz")), sep = "\t")
  n <- table(key); fwrite(data.table(sample = names(n), n_cells = as.integer(n)), file.path(dirname(D), paste0("pb_mg_", feat, "_ncells.tsv")), sep = "\t")
  cat(feat, dim(agg), "\n"); print(n)
}
