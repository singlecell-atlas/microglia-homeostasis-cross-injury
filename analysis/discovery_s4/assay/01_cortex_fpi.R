#!/usr/bin/env Rscript
# discovery_s4 / assay / 01 — Stage 3b C1 (plan: docs/analysis_plans/stage4a_analysis_plan.md, C1): cortex-only GSE180862 FPI
# test of the frozen Koupourtidou stab-wound signature (results/discovery_s3_comparators/koupourtidou_signature.tsv).
# Scoring is a verbatim copy of discovery_s2_programs/01_programme_scores.R (background-relative score, 20 bins from control
# means, curated genes excluded from the background, filterByExpr + TMM per test, linear model contrast injuryTBI).
# Designs: cortex pseudobulks only (one per animal), 24 h and 7 d separately, astrocytes and microglia.
suppressPackageStartupMessages({library(edgeR); library(data.table)})
P <- Sys.getenv("GLIA_REPO_ROOT", "."); NBIN <- 20
OUT <- file.path(P, "results/discovery_s4/assay"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
res <- list()
for (VAR in c("clean", "clean_amb")) {
cts <- as.matrix(read.delim(gzfile(file.path(P, "results/contamination_v4", paste0("combined_counts_", VAR, ".tsv.gz"))), row.names = 1, check.names = FALSE))
colnames(cts) <- sub("__", "||", colnames(cts), fixed = TRUE); genes <- rownames(cts)
meta <- fread(file.path(P, "results/contamination_v4", paste0("combined_meta_", VAR, ".tsv")))
can <- unique(fread(file.path(P, "metadata/canonical_sample_metadata_v1.tsv"))[, .(sample, sample_title)])
m <- meta[study == "GSE180862" & tissue == "cortex"]; m[, title := can$sample_title[match(sample, can$sample)]]
m[, unit := paste0(timepoint, "_", injury, "_", gsub("[^0-9]", "", title))]
pr <- fread(file.path(P, "analysis/discovery_s2_programs/programmes_curated.tsv"), sep = "\t")
sets <- lapply(pr$genes, function(g) if (startsWith(g, "PATTERN:")) grep(sub("PATTERN:", "", g), genes, value = TRUE) else intersect(strsplit(g, ",")[[1]], genes))
curated_all <- unique(unlist(sets))
xs <- fread(file.path(P, "results/discovery_s3_comparators/koupourtidou_signature.tsv")); XS <- lapply(split(xs$gene, xs$programme), intersect, genes)
one <- function(yv, XX, con) {
  if (qr(XX)$rank < ncol(XX) || nrow(XX) - ncol(XX) < 1) return(c(NA, NA, NA))
  XtXi <- solve(crossprod(XX)); b <- XtXi %*% crossprod(XX, yv); r <- yv - XX %*% b; dfr <- nrow(XX) - ncol(XX)
  cc <- con[colnames(XX)]; cc[is.na(cc)] <- 0; s2 <- sum(r^2) / dfr
  c(sum(cc * b), sqrt(s2 * as.numeric(t(cc) %*% XtXi %*% cc)), dfr) }
for (tp in c("24h", "7d")) for (ct in c("Astrocyte", "Microglia")) {
  d <- m[timepoint == tp & celltype == ct & n_cells >= 10]
  ids <- d$pseudobulk_id <- sub("__", "||", d$pseudobulk_id, fixed = TRUE)
  if (nrow(d) < 4 || !all(ids %in% colnames(cts))) { message("skip ", tp, " ", ct); next }
  X <- cbind(`X.Intercept.` = 1, injuryTBI = as.numeric(d$injury == "TBI")); con <- c(`X.Intercept.` = 0, injuryTBI = 1)
  y <- DGEList(cts[, ids]); keep <- filterByExpr(y, design = X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lc <- cpm(y, log = TRUE, prior.count = 2); isc <- d$injury == "Control"
  cm <- rowMeans(lc[, isc, drop = FALSE]); bin <- cut(rank(cm, ties.method = "first"), NBIN, labels = FALSE); names(bin) <- rownames(lc)
  ex <- unique(c(curated_all, unlist(XS))); pool0 <- !(rownames(lc) %in% ex)
  bsum <- rowsum(lc[pool0, , drop = FALSE], bin[pool0]); bn <- as.vector(table(factor(bin[pool0], levels = sort(unique(bin[pool0])))))
  rownames(bsum) <- sort(unique(bin[pool0]))
  for (s in names(XS)) {
    gs <- intersect(XS[[s]], rownames(lc)); if (length(gs) < 4) next
    gb <- bin[gs]; w <- table(gb) / length(gs); bb <- names(w)
    bm <- sapply(bb, function(b) { inpool <- gs[gb == as.integer(b) & pool0[match(gs, rownames(lc))]]
      (bsum[b, ] - colSums(lc[inpool, , drop = FALSE])) / (bn[match(b, rownames(bsum))] - length(inpool)) })
    bg <- as.vector(matrix(bm, ncol = length(bb)) %*% as.numeric(w)); sc <- colMeans(lc[gs, , drop = FALSE]) - bg
    a <- one(sc, X, con)
    res[[length(res) + 1]] <- data.table(variant = VAR, region = "cortex", timepoint = tp, celltype = ct, programme = s, n_genes = length(gs),
      n_tbi = sum(!isc), n_ctrl = sum(isc), units = paste(d$unit, collapse = ","), est = a[1], se = a[2], df = a[3])
  }
}
}
R <- rbindlist(res); R[, lo := est - qt(.975, df) * se]; R[, hi := est + qt(.975, df) * se]
fwrite(R, file.path(OUT, "cortex_fpi_koupourtidou.tsv"), sep = "\t"); print(R[, .(variant, timepoint, celltype, programme, n_genes, n_tbi, n_ctrl, est, lo, hi)])
