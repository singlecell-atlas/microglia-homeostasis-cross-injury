#!/usr/bin/env Rscript
# discovery_s2_programs / 01: sample-level, expression-matched programme scores for every v4 test (pre-specified in
# docs/analysis_plans/stage2_analysis_plan.md). Usage: 01_programme_scores.R <variant: clean|clean_amb> <family: curated|go>
# Units, sample sets and designs are exactly those of results/deg_v4/clean/designs (v4 laboratory-level tests and strata).
suppressPackageStartupMessages({library(edgeR); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); VAR <- args[1]; FAM <- args[2]
# optional 3rd argument (Stage 3, D80): a TSV (programme, gene) of extra sets scored INSTEAD of the curated ones, with the curated
# background exclusions kept; written to effects_<file stem>.tsv.gz. Without it the script is unchanged.
EXTRA <- if (length(args) >= 3) args[3] else NA; TAG <- if (is.na(EXTRA)) FAM else sub("\\.tsv$", "", basename(EXTRA))
stopifnot(VAR %in% c("clean", "clean_amb"), FAM %in% c("curated", "go"))
P <- Sys.getenv("GLIA_REPO_ROOT", "."); S <- file.path(P, "analysis/discovery_s2_programs")
OUT <- file.path(P, "results/discovery_s2_programs", VAR); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
NBIN <- 20                                                              # expression bins for background matching

cts <- as.matrix(read.delim(gzfile(file.path(P, "results/contamination_v4", paste0("combined_counts_", VAR, ".tsv.gz"))), row.names = 1, check.names = FALSE))
meta <- fread(file.path(P, "results/contamination_v4", paste0("combined_meta_", VAR, ".tsv"))); meta <- meta[pseudobulk_id %in% colnames(cts)]
can <- unique(fread(file.path(P, "metadata/canonical_sample_metadata_v1.tsv"))[, .(sample, sample_title)])
exm <- fread(file.path(P, "results/expanded_8study/meta/expansion_sample_metadata.tsv"))
meta[, title := fifelse(sample %in% can$sample, can$sample_title[match(sample, can$sample)], exm$title[match(sample, exm$gsm)])]
# animal-level aggregation for GSE180862 / GSE247339 (identical rule to deg_v4/analysis.R)
for (st in c("GSE180862", "GSE247339")) {
  m <- unique(meta[study == st], by = "pseudobulk_id")
  if (st == "GSE180862") m[, unit := paste0(timepoint, "_", injury, "_", gsub("[^0-9]", "", title))] else m[, unit := paste0(timepoint, "_", injury, "_", sub(".*rep", "", title))]
  agg <- m[, .(ids = list(pseudobulk_id)), by = .(unit, celltype)]
  A <- sapply(agg$ids, function(i) rowSums(cts[, i, drop = FALSE])); colnames(A) <- paste0(agg$unit, "||", agg$celltype)
  cts <- cbind(cts, A)
}
colnames(cts) <- sub("__", "||", colnames(cts), fixed = TRUE)
genes <- rownames(cts)

# ---- programmes ----
if (FAM == "curated") {
  pr <- fread(file.path(S, "programmes_curated.tsv"), sep = "\t")
  sets <- lapply(pr$genes, function(g) if (startsWith(g, "PATTERN:")) grep(sub("PATTERN:", "", g), genes, value = TRUE) else intersect(strsplit(g, ",")[[1]], genes))
  names(sets) <- pr$programme
  curated_all <- unique(unlist(sets))
} else {
  L <- strsplit(readLines(file.path(P, "results/resources/go_bp_mouse.gmt")), "\t")
  sets <- lapply(L, function(x) intersect(x[-(1:2)], genes)); names(sets) <- vapply(L, function(x) paste0(x[2], " ", x[1]), "")
  curated_all <- character(0)
}

# ---- data-driven identity sets: leave-one-laboratory-out, controls only (curated family only) ----
MAJOR <- c("Microglia", "Astrocyte", "Oligodendrocyte", "OPC", "Endothelial", "Pericyte", "Neuron_pan", "Ependymal")
ctrl <- meta[injury == "Control" & celltype %in% MAJOR & n_cells >= 50]
lc_all <- cpm(cts[, ctrl$pseudobulk_id |> sub(pattern = "__", replacement = "||", fixed = TRUE)], log = TRUE, prior.count = 2)
ident_sets <- function(drop_lab) {
  keep <- ctrl$lab != drop_lab
  mm <- sapply(MAJOR, function(ct) { i <- keep & ctrl$celltype == ct
    # mean over laboratories of the laboratory means, so that no single large laboratory dominates
    labs <- unique(ctrl$lab[i]); rowMeans(sapply(labs, function(l) rowMeans(lc_all[, i & ctrl$lab == l, drop = FALSE]))) })
  out <- list()
  for (ct in MAJOR) { spec <- mm[, ct] - apply(mm[, setdiff(MAJOR, ct), drop = FALSE], 1, max)
    ok <- mm[, ct] >= 5; o <- order(-spec); o <- o[ok[o]]; out[[paste0("ident_", ct)]] <- rownames(mm)[o[1:50]] }
  out
}
if (!is.na(EXTRA)) { stopifnot(FAM == "curated"); xs <- fread(EXTRA); XS <- lapply(split(xs$gene, xs$programme), intersect, genes) }
LABS <- unique(meta$lab); IDENT <- if (FAM == "curated") setNames(lapply(LABS, ident_sets), LABS) else NULL
if (FAM == "curated") fwrite(rbindlist(lapply(names(IDENT), function(l) rbindlist(lapply(names(IDENT[[l]]), function(s) data.table(held_out_lab = l, set = s, gene = IDENT[[l]][[s]]))))), file.path(OUT, "identity_sets_leave_one_lab_out.tsv"), sep = "\t")

# ---- tests: every design written by deg_v4 ----
D <- file.path(P, "results/deg_v4/clean/designs")
files <- list.files(D, pattern = "\\.tsv$"); files <- files[!grepl("^INTERACTION|^INJURYMODEL", files)]
labmap <- unique(meta[, .(study, lab)])
EXCL <- c("Erythrocyte", "Macrophage", "Monocyte", "Unknown", "B_cell", "Neutrophil", "Dendritic", "T_cell")
res <- list(); scores <- list()
PRIMARY <- c("LAB_Jha_Pitt", "LAB_Ji_Petretto", "GSE290150_CCI_24h", "GSE180862_FPI_24h")
one <- function(yv, XX, con) {
  if (qr(XX)$rank < ncol(XX) || nrow(XX) - ncol(XX) < 1) return(c(NA, NA, NA))
  XtXi <- solve(crossprod(XX)); b <- XtXi %*% crossprod(XX, yv); r <- yv - XX %*% b; dfr <- nrow(XX) - ncol(XX)
  cc <- con[colnames(XX)]; cc[is.na(cc)] <- 0; s2 <- sum(r^2) / dfr
  c(sum(cc * b), sqrt(s2 * as.numeric(t(cc) %*% XtXi %*% cc)), dfr) }
for (f in files) {
  test <- sub("__[^_]+(_[^_]+)?\\.tsv$", "", f); ct <- sub("\\.tsv$", "", sub(".*__", "", f))
  if (ct %in% EXCL) next
  if (FAM == "go" && !(test %in% PRIMARY)) next
  d <- fread(file.path(D, f)); mcols <- intersect(c("unit", "pseudobulk_id", "sample", "title", "injury", "group", "sex", "tissue", "day", "n_cells"), names(d))
  X <- as.matrix(d[, setdiff(names(d), mcols), with = FALSE]); ids <- sub("__", "||", d$pseudobulk_id, fixed = TRUE)
  if (!all(ids %in% colnames(cts))) { message("skip (ids missing): ", f); next }
  if ("injuryTBI" %in% colnames(X)) { con <- setNames(as.numeric(colnames(X) == "injuryTBI"), colnames(X)) } else {
    g <- grep("^group", colnames(X), value = TRUE); ctl <- intersect(g, c("groupnaive", "groupctrl")); tbi <- setdiff(g, ctl)
    con <- setNames(rep(0, ncol(X)), colnames(X)); con[tbi] <- 1 / length(tbi); con[ctl] <- -1 }
  lab <- if (startsWith(test, "LAB_")) sub("^LAB_", "", sub("_(male_only|with_rCHI)$", "", test)) else labmap$lab[match(sub("_.*", "", sub("^SENS_", "", test)), labmap$study)]
  y <- DGEList(cts[, ids]); keep <- filterByExpr(y, design = X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  lc <- cpm(y, log = TRUE, prior.count = 2); isc <- d$injury == "Control"
  cm <- rowMeans(lc[, isc, drop = FALSE]); bin <- cut(rank(cm, ties.method = "first"), NBIN, labels = FALSE); names(bin) <- rownames(lc)
  raw <- cts[, ids]; mtf <- colSums(raw[grepl("^mt-", genes), , drop = FALSE]) / colSums(raw)
  idx <- data.table(pseudobulk_id = ids, log_cells = log(d$n_cells), log_lib = log(colSums(raw)), mt_fraction = mtf)
  setlist <- sets; ex <- curated_all
  if (FAM == "curated") { il <- IDENT[[lab]]; setlist <- c(sets, il); ex <- unique(c(curated_all, unlist(il))) }
  if (!is.na(EXTRA)) { setlist <- XS; ex <- unique(c(ex, unlist(XS))) }
  pool0 <- !(rownames(lc) %in% ex)
  bsum <- rowsum(lc[pool0, , drop = FALSE], bin[pool0]); bn <- as.vector(table(factor(bin[pool0], levels = sort(unique(bin[pool0])))))
  rownames(bsum) <- sort(unique(bin[pool0]))
  Xc <- cbind(X, log_cells = idx$log_cells); Xm <- cbind(X, mt_fraction = idx$mt_fraction)
  for (s in names(setlist)) {
    gs <- intersect(setlist[[s]], rownames(lc)); if (length(gs) < ifelse(FAM == "go", 10, 4)) next
    gb <- bin[gs]; w <- table(gb) / length(gs); bb <- names(w)
    bm <- sapply(bb, function(b) { inpool <- gs[gb == as.integer(b) & pool0[match(gs, rownames(lc))]]
      (bsum[b, ] - colSums(lc[inpool, , drop = FALSE])) / (bn[match(b, rownames(bsum))] - length(inpool)) })
    bg <- as.vector(matrix(bm, ncol = length(bb)) %*% as.numeric(w))
    sc_raw <- colMeans(lc[gs, , drop = FALSE]); sc <- sc_raw - bg
    a <- one(sc, X, con); b <- one(sc_raw, X, con); a2 <- one(sc, Xc, con); a3 <- one(sc, Xm, con)
    res[[length(res) + 1]] <- data.table(test = test, lab = lab, celltype = ct, programme = s, n_genes = length(gs), n_tbi = sum(!isc), n_ctrl = sum(isc),
      est = a[1], se = a[2], df = a[3], est_raw = b[1], se_raw = b[2], est_adj_cells = a2[1], se_adj_cells = a2[2], df_adj_cells = a2[3],
      est_adj_mt = a3[1], se_adj_mt = a3[2], df_adj_mt = a3[3])
    if (FAM == "curated") scores[[length(scores) + 1]] <- data.table(test = test, lab = lab, celltype = ct, programme = s, pseudobulk_id = ids, unit = d$unit, injury = d$injury,
      group = if ("group" %in% names(d)) d$group else d$injury, sex = d$sex, score = sc, score_raw = sc_raw)
  }
  if (FAM == "curated") scores[[length(scores) + 1]] <- data.table(test = test, lab = lab, celltype = ct, programme = rep(c("idx_log_cells", "idx_log_lib", "idx_mt_fraction"), length(ids)),
      pseudobulk_id = rep(ids, each = 3), unit = rep(d$unit, each = 3), injury = rep(d$injury, each = 3), group = rep(if ("group" %in% names(d)) d$group else d$injury, each = 3),
      sex = rep(d$sex, each = 3), score = as.vector(t(as.matrix(idx[, .(log_cells, log_lib, mt_fraction)]))), score_raw = NA_real_)
  message(f, " done")
}
R <- rbindlist(res); R[, t := est / se]; R[, p := 2 * pt(-abs(t), df)]; R[, p_up := pt(-t, df)]; R[, p_down := pt(t, df)]
fwrite(R, file.path(OUT, paste0("effects_", TAG, ".tsv.gz")), sep = "\t")
if (FAM == "curated" && is.na(EXTRA)) fwrite(rbindlist(scores), file.path(OUT, "sample_scores_curated.tsv.gz"), sep = "\t")
cat("tests:", uniqueN(R$test), " rows:", nrow(R), "\n")
