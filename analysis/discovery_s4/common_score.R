#!/usr/bin/env Rscript
# discovery_s4 / common_score.R — generic background-relative programme scorer for NEW count data (plan:
# docs/analysis_plans/stage4b_analysis_plan.md, "Common scoring"). Verbatim copy of the scoring block of
# discovery_s2_programs/01_programme_scores.R: filterByExpr + TMM logCPM (prior 2), 20 bins from control means, curated genes
# excluded from the background, >= 4 genes per programme. Optionally a non-count input (log2 expression, e.g. microarray RMA):
# then filterByExpr/TMM are skipped and the matrix is used as is.
# Usage: common_score.R <counts.tsv(.gz): genes x samples> <samples.tsv: sample, group, is_ctrl[, stratum]> <out.tsv> [log2]
suppressPackageStartupMessages({library(edgeR); library(data.table)})
a <- commandArgs(trailingOnly = TRUE); LOG2 <- length(a) >= 4 && a[4] == "log2"
P <- Sys.getenv("GLIA_REPO_ROOT", "."); NBIN <- 20
cts <- as.matrix(read.delim(if (grepl("gz$", a[1])) gzfile(a[1]) else a[1], row.names = 1, check.names = FALSE))
sm <- fread(a[2]); sm <- sm[sample %in% colnames(cts)]; cts <- cts[, sm$sample, drop = FALSE]
genes <- rownames(cts)
pr <- fread(file.path(P, "analysis/discovery_s2_programs/programmes_curated.tsv"), sep = "\t")
sets <- lapply(pr$genes, function(g) if (startsWith(g, "PATTERN:")) grep(sub("PATTERN:", "", g), genes, value = TRUE) else intersect(strsplit(g, ",")[[1]], genes))
names(sets) <- pr$programme
if ("extra" %in% names(Sys.getenv()) && nzchar(Sys.getenv("extra"))) { xs <- fread(Sys.getenv("extra")); for (s in unique(xs$programme)) sets[[s]] <- intersect(xs[programme == s]$gene, genes) }
curated_all <- unique(unlist(sets))
isc <- as.logical(sm$is_ctrl)
if (LOG2) { lc <- cts } else {
  grp <- factor(sm$group); X <- model.matrix(~grp)
  y <- DGEList(cts); keep <- filterByExpr(y, design = X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lc <- cpm(y, log = TRUE, prior.count = 2) }
cm <- rowMeans(lc[, isc, drop = FALSE]); bin <- cut(rank(cm, ties.method = "first"), NBIN, labels = FALSE); names(bin) <- rownames(lc)
pool0 <- !(rownames(lc) %in% curated_all)
bsum <- rowsum(lc[pool0, , drop = FALSE], bin[pool0]); bn <- as.vector(table(factor(bin[pool0], levels = sort(unique(bin[pool0])))))
rownames(bsum) <- sort(unique(bin[pool0]))
out <- list()
for (s in names(sets)) {
  gs <- intersect(sets[[s]], rownames(lc)); if (length(gs) < 4) next
  gb <- bin[gs]; w <- table(gb) / length(gs); bb <- names(w)
  bm <- sapply(bb, function(b) { inpool <- gs[gb == as.integer(b) & pool0[match(gs, rownames(lc))]]
    (bsum[b, ] - colSums(lc[inpool, , drop = FALSE])) / (bn[match(b, rownames(bsum))] - length(inpool)) })
  bg <- as.vector(matrix(bm, ncol = length(bb)) %*% as.numeric(w))
  out[[s]] <- data.table(sample = colnames(lc), programme = s, n_genes = length(gs), score = colMeans(lc[gs, , drop = FALSE]) - bg)
}
R <- merge(rbindlist(out), sm, by = "sample"); fwrite(R, a[3], sep = "\t"); cat("scored", uniqueN(R$programme), "programmes x", ncol(lc), "samples\n")
