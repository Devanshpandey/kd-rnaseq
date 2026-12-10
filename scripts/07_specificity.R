#!/usr/bin/env Rscript
# POST HOC (ANALYSIS_PLAN.md, "Post hoc analyses", item 1): is the ANGPTL3-arm pathway signal
# specific to ANGPTL3 silencing, or carried by genes that move the same way under the PCSK9 siRNA?
# Run after 05/06. Only the gene sets already significant in ANGPTL3 vs CTRL are examined.
code <- Sys.getenv("KD_CODE"); stopifnot(nzchar(code))
source(file.path(code, "R", "kd_functions.R"))
set.seed(42)
quant <- Sys.getenv("KD_QUANT"); ref <- Sys.getenv("KD_REF"); res <- Sys.getenv("KD_RESULTS")
rel <- Sys.getenv("MSIGDB_RELEASE")
stopifnot(nzchar(quant), nzchar(ref), nzchar(res), nzchar(rel))
de <- file.path(res, "de"); pw <- file.path(res, "pathways"); out <- file.path(res, "specificity")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

gate <- fread(file.path(de, "gate_by_contrast.csv"))
if (!isTRUE(gate[contrast == "ANGPTL3_vs_CTRL"]$eligible)) stop("ANGPTL3 arm did not pass the gate")

a3 <- fread(file.path(de, "ANGPTL3_vs_CTRL.csv"))
p9 <- fread(file.path(de, "PCSK9_vs_CTRL.csv"))
shared <- fread(file.path(de, "shared_both_single_arms.csv"))
sig <- fread(file.path(pw, "gsea_significant.csv"))[contrast == "ANGPTL3_vs_CTRL"]
stopifnot(nrow(shared) > 0, nrow(sig) > 0, !anyDuplicated(shared$gene_id))
gmt <- c(hallmark = file.path(ref, sprintf("h.all.v%s.symbols.gmt", rel)),
         reactome = file.path(ref, sprintf("c2.cp.reactome.v%s.symbols.gmt", rel)))
sets <- lapply(gmt, fgsea::gmtPathways)

# ---- A. how much of each leading edge is in the shared set ------------------------------
le <- sig[, .(gene = unlist(strsplit(leadingEdge, ";"))), by = .(collection, pathway)]
le[, in_shared := gene %in% shared$symbol]
A <- le[, .(leading_edge_n = .N, leading_edge_shared = sum(in_shared)), by = .(collection, pathway)]
A[, leading_edge_shared_pct := round(100 * leading_edge_shared / leading_edge_n, 1)]

# ---- B. GSEA on ANGPTL3 vs CTRL with the shared genes removed ---------------------------
a3_rm <- a3[!gene_id %in% shared$gene_id]
stopifnot(nrow(a3) - nrow(a3_rm) == nrow(shared))
B <- rbindlist(lapply(names(sets), function(coll) {
  g <- run_gsea(a3_rm, sets[[coll]]); g[, collection := coll]; g
}))
fwrite(B, file.path(out, "gsea_ANGPTL3_vs_CTRL_shared_removed.csv"))

# ---- C. direct contrast: ANGPTL3 siRNA vs PCSK9 siRNA -----------------------------------
samples <- read_samples(file.path(code, "config", "samples.tsv"))
gene_map <- unique(fread(file.path(ref, "tx2gene.tsv"))[, .(gene_id, symbol)])
txi <- load_txi(quant, samples, file.path(ref, "tx2gene.tsv"))
fit <- fit_model(DESeqDataSetFromTximport(txi, samples, ~ group), ~ group)
r <- results(fit, contrast = c("group", "ANGPTL3", "PCSK9"), alpha = 0.05)
direct <- add_symbols(data.table(gene_id = rownames(r), baseMean = r$baseMean,
                                 log2FC_mle = r$log2FoldChange, lfcSE = r$lfcSE, stat = r$stat,
                                 pvalue = r$pvalue, padj = r$padj), gene_map)
stopifnot(setequal(direct$gene_id, a3$gene_id))
fwrite(direct[order(pvalue)], file.path(out, "ANGPTL3_vs_PCSK9.csv"))
C <- rbindlist(lapply(names(sets), function(coll) {
  g <- run_gsea(direct, sets[[coll]]); g[, collection := coll]; g
}))
fwrite(C, file.path(out, "gsea_ANGPTL3_vs_PCSK9.csv"))

# ---- per-pathway verdict ----------------------------------------------------------------
v <- merge(sig[, .(collection, pathway, size, NES, padj)], A, by = c("collection", "pathway"))
v <- merge(v, B[, .(collection, pathway, NES_shared_removed = NES, padj_shared_removed = padj)],
           by = c("collection", "pathway"), all.x = TRUE)
v <- merge(v, C[, .(collection, pathway, NES_vs_PCSK9_arm = NES, padj_vs_PCSK9_arm = padj)],
           by = c("collection", "pathway"), all.x = TRUE)
ok <- function(nes, padj, ref_nes) !is.na(padj) & padj < 0.05 & sign(nes) == sign(ref_nes)
v[, survives_removal := ok(NES_shared_removed, padj_shared_removed, NES)]
v[, survives_vs_PCSK9_arm := ok(NES_vs_PCSK9_arm, padj_vs_PCSK9_arm, NES)]
v[, verdict := fifelse(survives_removal & survives_vs_PCSK9_arm, "specific",
               fifelse(survives_removal | survives_vs_PCSK9_arm, "partly shared", "shared"))]
setorder(v, collection, padj)
fwrite(v, file.path(out, "pathway_specificity.csv"))
print(v[, .(collection, pathway, NES = round(NES, 2), le_shared_pct = leading_edge_shared_pct,
            NES_rm = round(NES_shared_removed, 2), padj_rm = signif(padj_shared_removed, 2),
            NES_dir = round(NES_vs_PCSK9_arm, 2), padj_dir = signif(padj_vs_PCSK9_arm, 2), verdict)],
      nrows = 100)
print(v[, .N, by = .(collection, verdict)])

# ---- context: how alike are the two single arms overall ---------------------------------
m <- merge(a3[, .(gene_id, stat_a3 = stat, padj_a3 = padj)], p9[, .(gene_id, stat_p9 = stat, padj_p9 = padj)],
           by = "gene_id")
m <- m[!is.na(stat_a3) & !is.na(stat_p9)]
both <- m[!is.na(padj_a3) & !is.na(padj_p9) & padj_a3 < 0.05 & padj_p9 < 0.05]
ctx <- data.table(
  genes = nrow(m),
  stat_correlation = cor(m$stat_a3, m$stat_p9),
  note = "both contrasts share the same 3 controls, so a correlation near 0.5 is expected with no shared biology",
  sig_in_both = nrow(both), same_direction = sum(sign(both$stat_a3) == sign(both$stat_p9)),
  n_sig_a3 = sum(m$padj_a3 < 0.05, na.rm = TRUE), n_sig_p9 = sum(m$padj_p9 < 0.05, na.rm = TRUE),
  n_sig_direct_contrast = sum(direct$padj < 0.05, na.rm = TRUE))
fwrite(ctx, file.path(out, "arm_similarity.csv"))
print(t(ctx))
message("specificity check complete")
