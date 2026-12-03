#!/usr/bin/env Rscript
# discovery_s3_comparators / 02: programme effects (identical estimator to discovery_s2_programs/01_programme_scores.R) and
# gene-level edgeR QL effects (identical fit to deg_v4/analysis.R) for every comparator laboratory and contrast.
# Pre-specified in docs/analysis_plans/stage3_analysis_plan.md §3. Usage: 02_scores.R <clean|clean_amb>
suppressPackageStartupMessages({library(edgeR); library(data.table)})
args <- commandArgs(trailingOnly = TRUE); VAR <- args[1]; stopifnot(VAR %in% c("clean", "clean_amb"))
# optional 2nd argument: TSV (programme, gene) of extra sets scored instead of the curated ones (same background exclusions)
EXTRA <- if (length(args) >= 2) args[2] else NA; TAG <- if (is.na(EXTRA)) "curated" else sub("\\.tsv$", "", basename(EXTRA))
P <- Sys.getenv("GLIA_REPO_ROOT", "."); R3 <- file.path(P, "results/discovery_s3_comparators")
OUT <- file.path(R3, VAR); dir.create(OUT, recursive = TRUE, showWarnings = FALSE); NBIN <- 20
MAJOR <- c("Microglia", "Astrocyte", "Oligodendrocyte", "OPC", "Endothelial", "Pericyte", "Neuron_pan", "Ependymal")
TESTCT <- c("Microglia", "Astrocyte", "Oligodendrocyte", "OPC", "Endothelial", "Pericyte", "Neuron_pan")
SM <- fread(file.path(R3, "comparator_sample_metadata.tsv"))
# contrasts: test name, study, groups of the design, contrast (group weights); 'group' = injury for two-arm studies, timepoint otherwise
TESTS <- list(
  list("LAB_Hao_GSE174574", "GSE174574", "injury", c(Stroke = 1, Control = -1)),
  list("LAB_Lv_GSE245386", "GSE245386", "injury", c(Stroke = 1, Control = -1)),
  list("LAB_Dong_GSE332910", "GSE332910", "timepoint", c(`24h` = 1, sham = -1)),
  list("Dong_GSE332910_0h", "GSE332910", "timepoint", c(`0h` = 1, sham = -1)),
  list("Dong_GSE332910_7d", "GSE332910", "timepoint", c(`7d` = 1, sham = -1)),
  list("Dong_GSE332910_14d", "GSE332910", "timepoint", c(`14d` = 1, sham = -1)),
  list("Dong_GSE332910_7d_vs_24h", "GSE332910", "timepoint", c(`7d` = 1, `24h` = -1)),
  list("LAB_ZhangW_GSE349751", "GSE349751", "injury", c(Stroke = 1, Control = -1)),
  list("LAB_LiP_GSE319066", "GSE319066", "timepoint", c(`1d` = 1, sham = -1)),
  list("LiP_GSE319066_3d", "GSE319066", "timepoint", c(`3d` = 1, sham = -1)),
  list("LiP_GSE319066_3d_vs_1d", "GSE319066", "timepoint", c(`3d` = 1, `1d` = -1)),
  list("LAB_Ninkovic_GSE226207", "GSE226207", "timepoint", c(`3d` = 1, intact = -1)),
  list("Ninkovic_GSE226207_5d", "GSE226207", "timepoint", c(`5d` = 1, intact = -1)))

# ---- comparator pseudobulks ----
pbs <- list(); nc <- list()
for (st in unique(SM$study)) {
  f <- file.path(R3, "contamination", st, paste0("pb_", VAR, ".tsv.gz")); if (!file.exists(f)) { message("missing ", st); next }
  pbs[[st]] <- as.matrix(read.delim(gzfile(f), row.names = 1, check.names = FALSE))
  n <- fread(file.path(R3, "contamination", st, paste0("pb_", VAR, "_ncells.tsv"))); setnames(n, c("pseudobulk_id", "n_cells")); nc[[st]] <- n
}
NC <- rbindlist(nc)

# ---- programmes (unchanged) and identity sets from the v4 controls of the four primary TBI laboratories ----
S2 <- file.path(P, "analysis/discovery_s2_programs")
v4 <- as.matrix(read.delim(gzfile(file.path(P, "results/contamination_v4", paste0("combined_counts_", VAR, ".tsv.gz"))), row.names = 1, check.names = FALSE))
v4m <- fread(file.path(P, "results/contamination_v4", paste0("combined_meta_", VAR, ".tsv"))); v4m <- v4m[pseudobulk_id %in% colnames(v4)]
PRIMLAB <- c("Jha_Pitt", "Ji_Petretto", "Dietrich_Miami", "Yang_UCLA"); PRIMST <- c("GSE269748", "GSE277487", "GSE290150", "GSE180862")
ctrl <- v4m[injury == "Control" & celltype %in% MAJOR & n_cells >= 50 & study %in% PRIMST]
lc_all <- cpm(v4[, ctrl$pseudobulk_id], log = TRUE, prior.count = 2)
mm <- sapply(MAJOR, function(ct) { i <- ctrl$celltype == ct; labs <- unique(ctrl$lab[i]); rowMeans(sapply(labs, function(l) rowMeans(lc_all[, i & ctrl$lab == l, drop = FALSE]))) })
IDENT <- list(); for (ct in MAJOR) { spec <- mm[, ct] - apply(mm[, setdiff(MAJOR, ct), drop = FALSE], 1, max); ok <- mm[, ct] >= 5; o <- order(-spec); o <- o[ok[o]]; IDENT[[paste0("ident_", ct)]] <- rownames(mm)[o[1:50]] }
fwrite(rbindlist(lapply(names(IDENT), function(s) data.table(set = s, gene = IDENT[[s]]))), file.path(OUT, "identity_sets_v4_primary_controls.tsv"), sep = "\t")
pr <- fread(file.path(S2, "programmes_curated.tsv"), sep = "\t")
one <- function(yv, XX, con) {
  if (qr(XX)$rank < ncol(XX) || nrow(XX) - ncol(XX) < 1) return(c(NA, NA, NA))
  XtXi <- solve(crossprod(XX)); b <- XtXi %*% crossprod(XX, yv); r <- yv - XX %*% b; dfr <- nrow(XX) - ncol(XX)
  cc <- con[colnames(XX)]; cc[is.na(cc)] <- 0; s2 <- sum(r^2) / dfr
  c(sum(cc * b), sqrt(s2 * as.numeric(t(cc) %*% XtXi %*% cc)), dfr) }

res <- list(); scores <- list(); genes_out <- list(); comp <- list()
for (tt in TESTS) {
  test <- tt[[1]]; st <- tt[[2]]; gcol <- tt[[3]]; w <- tt[[4]]
  if (is.null(pbs[[st]])) next
  cts <- pbs[[st]]; genes <- rownames(cts)
  sets <- lapply(pr$genes, function(g) if (startsWith(g, "PATTERN:")) grep(sub("PATTERN:", "", g), genes, value = TRUE) else intersect(strsplit(g, ",")[[1]], genes)); names(sets) <- pr$programme
  curated_all <- unique(unlist(sets)); setlist <- c(sets, IDENT); ex <- unique(c(curated_all, unlist(IDENT)))
  if (!is.na(EXTRA)) { xs <- fread(EXTRA); XS <- lapply(split(xs$gene, xs$programme), intersect, genes); setlist <- XS; ex <- unique(c(ex, unlist(XS))) }
  sm <- SM[study == st]; lab <- sm$lab[1]
  for (ct in TESTCT) {
    ids <- paste0(sm$gsm, "||", ct); have <- ids %in% colnames(cts) & ids %in% NC$pseudobulk_id
    d <- sm[have]; ids <- ids[have]; if (!length(ids)) next
    d[, grp := make.names(get(gcol))]; ww <- setNames(w, make.names(names(w)))
    # every group of the contrast needs >= 2 replicates (plan §3); the design keeps all groups with >= 1 sample
    if (any(sapply(names(ww), function(g) sum(d$grp == g)) < 2)) next
    X <- model.matrix(~ 0 + grp, d); colnames(X) <- sub("^grp", "", colnames(X)); con <- setNames(rep(0, ncol(X)), colnames(X)); con[names(ww)] <- ww
    ctl_grp <- names(ww)[ww < 0]; isc <- d$grp %in% ctl_grp
    y <- DGEList(cts[, ids]); keep <- filterByExpr(y, design = X); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
    lc <- cpm(y, log = TRUE, prior.count = 2)
    cm <- rowMeans(lc[, isc, drop = FALSE]); bin <- cut(rank(cm, ties.method = "first"), NBIN, labels = FALSE); names(bin) <- rownames(lc)
    raw <- cts[, ids]; mtf <- colSums(raw[grepl("^mt-", genes), , drop = FALSE]) / colSums(raw); ncell <- NC$n_cells[match(ids, NC$pseudobulk_id)]
    Xc <- cbind(X, log_cells = log(ncell)); Xm <- cbind(X, mt_fraction = mtf)
    pool0 <- !(rownames(lc) %in% ex)
    bsum <- rowsum(lc[pool0, , drop = FALSE], bin[pool0]); bn <- as.vector(table(factor(bin[pool0], levels = sort(unique(bin[pool0]))))); rownames(bsum) <- sort(unique(bin[pool0]))
    for (s in names(setlist)) {
      gs <- intersect(setlist[[s]], rownames(lc)); if (length(gs) < 4) next
      gb <- bin[gs]; wt <- table(gb) / length(gs); bb <- names(wt)
      bm <- sapply(bb, function(b) { inpool <- gs[gb == as.integer(b) & pool0[match(gs, rownames(lc))]]
        (bsum[b, ] - colSums(lc[inpool, , drop = FALSE])) / (bn[match(b, rownames(bsum))] - length(inpool)) })
      bg <- as.vector(matrix(bm, ncol = length(bb)) %*% as.numeric(wt))
      sc_raw <- colMeans(lc[gs, , drop = FALSE]); sc <- sc_raw - bg
      a <- one(sc, X, con); b <- one(sc_raw, X, con); a2 <- one(sc, Xc, con); a3 <- one(sc, Xm, con)
      res[[length(res) + 1]] <- data.table(test = test, lab = lab, celltype = ct, programme = s, n_genes = length(gs), n_tbi = sum(d$grp %in% names(ww)[ww > 0]), n_ctrl = sum(isc),
        est = a[1], se = a[2], df = a[3], est_raw = b[1], se_raw = b[2], est_adj_cells = a2[1], se_adj_cells = a2[2], df_adj_cells = a2[3], est_adj_mt = a3[1], se_adj_mt = a3[2], df_adj_mt = a3[3])
      scores[[length(scores) + 1]] <- data.table(test = test, lab = lab, celltype = ct, programme = s, pseudobulk_id = ids, group = d$grp, score = sc, score_raw = sc_raw)
    }
    # gene level: edgeR QL robust (as deg_v4 fit())
    yd <- estimateDisp(y, X, robust = TRUE); f <- glmQLFit(yd, X, robust = TRUE); q <- glmQLFTest(f, contrast = con[colnames(X)])
    tt2 <- topTags(q, n = Inf, sort.by = "none")$table
    genes_out[[length(genes_out) + 1]] <- data.table(gene = rownames(tt2), logFC = tt2$logFC, SE = abs(tt2$logFC) / pmax(abs(qnorm(tt2$PValue / 2)), 1e-8), PValue = tt2$PValue, FDR = tt2$FDR,
                                                     lab = lab, celltype = ct, test = test, ctrl_logCPM = cm[rownames(tt2)])
    message(test, " ", ct, " n=", length(ids))
  }
}
R <- rbindlist(res); R[, t := est / se]; R[, p := 2 * pt(-abs(t), df)]; R[, p_up := pt(-t, df)]; R[, p_down := pt(t, df)]
fwrite(R, file.path(OUT, paste0("effects_", TAG, ".tsv.gz")), sep = "\t")
if (is.na(EXTRA)) { fwrite(rbindlist(scores), file.path(OUT, "sample_scores_curated.tsv.gz"), sep = "\t"); fwrite(rbindlist(genes_out), file.path(OUT, "gene_level.tsv.gz"), sep = "\t") }
cat("[", VAR, "] tests:", uniqueN(R$test), " rows:", nrow(R), " gene rows:", sum(sapply(genes_out, nrow)), "DONE\n")
