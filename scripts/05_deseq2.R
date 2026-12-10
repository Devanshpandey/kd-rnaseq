#!/usr/bin/env Rscript
# Differential expression for GSE312289, following ANALYSIS_PLAN.md.
code <- Sys.getenv("KD_CODE"); stopifnot(nzchar(code))
source(file.path(code, "R", "kd_functions.R"))
set.seed(42)
quant <- Sys.getenv("KD_QUANT"); ref <- Sys.getenv("KD_REF")
out <- file.path(Sys.getenv("KD_RESULTS"), "de")
stopifnot(nzchar(quant), nzchar(ref), nzchar(Sys.getenv("KD_RESULTS")))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out, c("GATE_PASSED", "GATE_FAILED")))

samples <- read_samples(file.path(code, "config", "samples.tsv"))
gene_map <- unique(fread(file.path(ref, "tx2gene.tsv"))[, .(gene_id, symbol)])

# ---- sample QC -------------------------------------------------------------------------
qc <- sample_qc(quant, samples)
fwrite(qc, file.path(out, "sample_qc.csv"))
print(qc)

txi <- load_txi(quant, samples, file.path(ref, "tx2gene.tsv"))
stopifnot(identical(colnames(txi$counts), samples$sample))
dds0 <- DESeqDataSetFromTximport(txi, samples, ~ group)

# ---- primary model ---------------------------------------------------------------------
fit <- fit_model(dds0, ~ group)
message("genes tested: ", nrow(fit))

vsd <- vst(fit, blind = TRUE)
v <- assay(vsd)
top <- head(order(matrixStats::rowVars(v), decreasing = TRUE), 500)
pc <- prcomp(t(v[top, ]))
pve <- pc$sdev^2 / sum(pc$sdev^2)
pca <- data.table(sample = rownames(pc$x), group = samples$group, rep = samples$rep,
                  PC1 = pc$x[, 1], PC2 = pc$x[, 2], pve1 = pve[1], pve2 = pve[2])
outside <- function(x) vapply(seq_along(x), function(i) x[i] < min(x[-i]) || x[i] > max(x[-i]), TRUE)
pca[, extreme := outside(PC1) | outside(PC2)]
pca <- merge(pca, qc[, .(sample, flagged)], by = "sample")
pca[, exclude_by_plan := flagged & extreme]
fwrite(pca, file.path(out, "pca.csv"))
if (any(pca$exclude_by_plan))
  stop("sample(s) meet the pre-specified exclusion rule: ",
       paste(pca[exclude_by_plan == TRUE]$sample, collapse = ", "),
       ". Record the exclusion under Deviations, remove from samples.tsv and rerun.")

tabs <- lapply(setNames(ARMS, paste0(ARMS, "_vs_CTRL")), function(a)
  add_symbols(contrast_vs_ctrl(fit, a), gene_map))
for (n in names(tabs)) fwrite(tabs[[n]][order(pvalue)], file.path(out, paste0(n, ".csv")))
fwrite(as.data.table(counts(fit, normalized = TRUE), keep.rownames = "gene_id"),
       file.path(out, "normalized_counts.csv"))

# ---- gate: knockdown confirmation ------------------------------------------------------
checks <- data.frame(contrast = c("ANGPTL3_vs_CTRL", "DOUBLE_vs_CTRL", "PCSK9_vs_CTRL", "DOUBLE_vs_CTRL"),
                     target = c("ANGPTL3", "ANGPTL3", "PCSK9", "PCSK9"))
kd <- knockdown_check(tabs, checks)
fwrite(kd, file.path(out, "knockdown_check.csv"))
print(kd)
# Applied per contrast (ANALYSIS_PLAN.md, Deviation 1). Ineligible contrasts are still tabulated
# but get no pathway analysis; if no contrast is eligible the run stops here.
gate <- gate_by_contrast(kd)
fwrite(gate, file.path(out, "gate_by_contrast.csv"))
print(gate)
if (!any(gate$eligible)) {
  writeLines("knockdown not confirmed in any contrast; nothing downstream may be interpreted",
             file.path(out, "GATE_FAILED"))
  quit(status = 1)
}
writeLines(c(format(Sys.time()), paste("eligible:", paste(gate[eligible == TRUE]$contrast, collapse = ", ")),
             paste("not eligible:", paste(gate[eligible == FALSE]$contrast, collapse = ", "))),
           file.path(out, "GATE_PASSED"))

# ---- interaction and sensitivity -------------------------------------------------------
inter <- add_symbols(interaction_table(dds0), gene_map)
fwrite(inter[order(pvalue)], file.path(out, "interaction.csv"))

fit_s <- fit_model(dds0, ~ rep + group)
sens <- rbindlist(lapply(ARMS, function(a) {
  s <- contrast_vs_ctrl(fit_s, a, shrink = FALSE)
  p <- tabs[[paste0(a, "_vs_CTRL")]]
  m <- merge(p[, .(gene_id, stat, padj)], s[, .(gene_id, stat_s = stat, padj_s = padj)], by = "gene_id")
  data.table(contrast = paste0(a, "_vs_CTRL"),
             n_sig_primary = sum(m$padj < 0.05, na.rm = TRUE),
             n_sig_rep_adjusted = sum(m$padj_s < 0.05, na.rm = TRUE),
             n_sig_both = sum(m$padj < 0.05 & m$padj_s < 0.05, na.rm = TRUE),
             stat_correlation = cor(m$stat, m$stat_s, use = "complete.obs"))
}))
fwrite(sens, file.path(out, "sensitivity_rep_adjusted.csv"))

# ---- summary against the published claims ----------------------------------------------
published <- c(ANGPTL3_vs_CTRL = 192, PCSK9_vs_CTRL = 88, DOUBLE_vs_CTRL = 219)
summ <- rbindlist(lapply(names(tabs), function(n) {
  t <- tabs[[n]]
  data.table(contrast = n, genes_tested = nrow(t), n_sig = sum(t$padj < 0.05, na.rm = TRUE),
             n_up = sum(t$padj < 0.05 & t$log2FC > 0, na.rm = TRUE),
             n_down = sum(t$padj < 0.05 & t$log2FC < 0, na.rm = TRUE),
             published_n_sig = published[[n]])
}))
summ <- rbind(summ, data.table(contrast = "interaction", genes_tested = nrow(inter),
                               n_sig = sum(inter$padj < 0.05, na.rm = TRUE),
                               n_up = sum(inter$padj < 0.05 & inter$log2FC_mle > 0, na.rm = TRUE),
                               n_down = sum(inter$padj < 0.05 & inter$log2FC_mle < 0, na.rm = TRUE),
                               published_n_sig = NA))
summ <- merge(summ, gate[, .(contrast, knockdown_gate = ifelse(eligible, "passed",
                                paste0("partial knockdown (", failed_targets, ")")))],
              by = "contrast", sort = FALSE)
stopifnot(nrow(summ) == 4)
fwrite(summ, file.path(out, "de_summary.csv"))
print(summ)

a3 <- tabs[["ANGPTL3_vs_CTRL"]]
claims <- rbind(gene_claim(a3, "PCSK9", "up"), gene_claim(a3, "SERPINA1", "down"),
                gene_claim(a3, "LMAN1", "down"))
claims[, contrast := "ANGPTL3_vs_CTRL"]
fwrite(claims, file.path(out, "published_claims.csv"))
print(claims)

# genes moving the same way in both single-knockdown arms: shared or off-target candidates
sh <- merge(tabs[["ANGPTL3_vs_CTRL"]][, .(gene_id, symbol, lfc_a3 = log2FC, padj_a3 = padj)],
            tabs[["PCSK9_vs_CTRL"]][, .(gene_id, lfc_p9 = log2FC, padj_p9 = padj)], by = "gene_id")
sh <- sh[!is.na(padj_a3) & !is.na(padj_p9) & padj_a3 < 0.05 & padj_p9 < 0.05 & sign(lfc_a3) == sign(lfc_p9)]
fwrite(sh[order(padj_a3)], file.path(out, "shared_both_single_arms.csv"))

writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
message("DE complete")
