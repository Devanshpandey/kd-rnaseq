# Every function the analysis uses. Scripts and tests both source this file.
suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

GROUP_LEVELS <- c("CTRL", "ANGPTL3", "PCSK9", "DOUBLE")
ARMS <- setdiff(GROUP_LEVELS, "CTRL")

# Read and validate the sample sheet. Returns a data.frame with explicit factor levels.
read_samples <- function(path) {
  s <- fread(path, colClasses = "character")
  req <- c("sample", "srx", "group", "siANGPTL3", "siPCSK9", "rep")
  miss <- setdiff(req, names(s))
  if (length(miss)) stop("samples.tsv lacks columns: ", paste(miss, collapse = ", "))
  if (anyDuplicated(s$sample)) stop("duplicated sample names")
  bad <- setdiff(s$group, GROUP_LEVELS)
  if (length(bad)) stop("unknown group: ", paste(bad, collapse = ", "))
  if (!all(GROUP_LEVELS %in% s$group)) stop("a group has no samples")
  a3 <- ifelse(s$group %in% c("ANGPTL3", "DOUBLE"), "yes", "no")
  p9 <- ifelse(s$group %in% c("PCSK9", "DOUBLE"), "yes", "no")
  if (!identical(a3, s$siANGPTL3) || !identical(p9, s$siPCSK9))
    stop("siANGPTL3 / siPCSK9 columns disagree with group")
  df <- as.data.frame(s)
  df$group <- factor(df$group, levels = GROUP_LEVELS)
  df$siANGPTL3 <- factor(df$siANGPTL3, levels = c("no", "yes"))
  df$siPCSK9 <- factor(df$siPCSK9, levels = c("no", "yes"))
  df$rep <- factor(df$rep)
  rownames(df) <- df$sample
  df
}

# Gene-level import of Salmon output. Missing files are a hard error.
load_txi <- function(quant_dir, samples, tx2gene_path) {
  files <- setNames(file.path(quant_dir, samples$sample, "quant.sf"), samples$sample)
  if (!all(file.exists(files)))
    stop("missing quant.sf for: ", paste(names(files)[!file.exists(files)], collapse = ", "))
  tx2gene <- fread(tx2gene_path)
  tximport::tximport(files, type = "salmon", tx2gene = tx2gene[, .(tx, gene_id)])
}

# Mapping rate and mapped pairs per sample, with the flags fixed in ANALYSIS_PLAN.md.
sample_qc <- function(quant_dir, samples, min_rate = 60, min_mapped = 1e7) {
  rbindlist(lapply(samples$sample, function(s) {
    m <- jsonlite::fromJSON(file.path(quant_dir, s, "aux_info", "meta_info.json"))
    data.table(sample = s, processed = m$num_processed, mapped = m$num_mapped,
               pct_mapped = m$percent_mapped,
               flagged = m$percent_mapped < min_rate || m$num_mapped < min_mapped)
  }))
}

filter_low <- function(dds, min_count = 10, min_samples = 3) {
  dds[rowSums(counts(dds) >= min_count) >= min_samples, ]
}

fit_model <- function(dds, design = ~ group) {
  design(dds) <- design
  DESeq(filter_low(dds), quiet = TRUE)
}

# One arm against CTRL. Positive log2FC means higher in the knockdown arm.
contrast_vs_ctrl <- function(dds, arm, alpha = 0.05, shrink = TRUE) {
  coef <- paste0("group_", arm, "_vs_CTRL")
  if (!coef %in% resultsNames(dds))
    stop("coefficient ", coef, " not in model; have: ", paste(resultsNames(dds), collapse = ", "))
  res <- results(dds, name = coef, alpha = alpha)
  out <- data.table(gene_id = rownames(res), baseMean = res$baseMean,
                    log2FC_mle = res$log2FoldChange, lfcSE = res$lfcSE, stat = res$stat,
                    pvalue = res$pvalue, padj = res$padj)
  if (shrink) {
    sh <- lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)
    stopifnot(identical(rownames(sh), out$gene_id))
    out[, log2FC := sh$log2FoldChange]
  } else {
    out[, log2FC := log2FC_mle]
  }
  out[, contrast := paste0(arm, "_vs_CTRL")]
  out[]
}

# Does the double knockdown differ from the sum of the two single knockdowns?
interaction_table <- function(dds, alpha = 0.05) {
  fit <- fit_model(dds, ~ siANGPTL3 + siPCSK9 + siANGPTL3:siPCSK9)
  coef <- "siANGPTL3yes.siPCSK9yes"
  if (!coef %in% resultsNames(fit)) stop("interaction coefficient missing")
  res <- results(fit, name = coef, alpha = alpha)
  data.table(gene_id = rownames(res), baseMean = res$baseMean, log2FC_mle = res$log2FoldChange,
             lfcSE = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj,
             contrast = "interaction")
}

add_symbols <- function(tab, gene_map) {
  gm <- unique(gene_map[, .(gene_id, symbol)])
  if (anyDuplicated(gm$gene_id)) stop("gene_id maps to more than one symbol")
  out <- merge(tab, gm, by = "gene_id", all.x = TRUE, sort = FALSE)
  if (anyNA(out$symbol)) stop("genes without a symbol in the map")
  out
}

# The gate. checks: data.frame(contrast, target). A target absent from a table is an error:
# a filtered-out target means the knockdown cannot be confirmed.
knockdown_check <- function(tabs, checks, max_lfc = -1, alpha = 0.05) {
  rbindlist(lapply(seq_len(nrow(checks)), function(i) {
    ct <- checks$contrast[i]; tg <- checks$target[i]
    if (!ct %in% names(tabs)) stop("no table for contrast ", ct)
    row <- tabs[[ct]][symbol == tg]
    if (nrow(row) != 1) stop("target ", tg, " has ", nrow(row), " rows in ", ct)
    data.table(contrast = ct, target = tg, log2FC = row$log2FC, padj = row$padj,
               pct_remaining = 100 * 2^row$log2FC,
               pass = !is.na(row$padj) && row$padj < alpha && row$log2FC <= max_lfc)
  }))
}

# Per-contrast gate (ANALYSIS_PLAN.md, Deviation 1): a contrast is eligible for pathway analysis
# only if every knockdown check belonging to it passes. `depends` names contrasts that inherit
# eligibility from others (the interaction term needs both knockdowns, i.e. the DOUBLE arm).
gate_by_contrast <- function(kd, depends = list(interaction = "DOUBLE_vs_CTRL")) {
  stopifnot(nrow(kd) > 0, !anyNA(kd$pass))
  g <- kd[, .(n_checks = .N, eligible = all(pass),
              failed_targets = paste(target[!pass], collapse = ";")), by = contrast]
  for (d in names(depends)) {
    src <- g[contrast %in% depends[[d]]]
    if (nrow(src) != length(depends[[d]])) stop("gate dependency of ", d, " not among the checks")
    g <- rbind(g, data.table(contrast = d, n_checks = sum(src$n_checks), eligible = all(src$eligible),
                             failed_targets = paste(src$failed_targets[src$failed_targets != ""],
                                                    collapse = ";")))
  }
  g[]
}

# A directional single-gene claim (used for the published claims).
gene_claim <- function(tab, symbol_, direction = c("up", "down"), alpha = 0.05) {
  direction <- match.arg(direction)
  row <- tab[symbol == symbol_]
  if (nrow(row) != 1) return(data.table(symbol = symbol_, direction, log2FC = NA_real_,
                                        padj = NA_real_, reproduced = NA))
  ok <- !is.na(row$padj) && row$padj < alpha &&
    if (direction == "up") row$log2FC > 0 else row$log2FC < 0
  data.table(symbol = symbol_, direction, log2FC = row$log2FC, padj = row$padj, reproduced = ok)
}

# Pre-ranked GSEA on the Wald statistic. One statistic per symbol (largest absolute value).
run_gsea <- function(tab, pathways, seed = 42, min_size = 15, max_size = 500) {
  d <- tab[!is.na(stat) & !is.na(symbol) & symbol != ""]
  d <- d[order(-abs(stat))][!duplicated(symbol)]
  ranks <- sort(setNames(d$stat, d$symbol), decreasing = TRUE)
  set.seed(seed)
  res <- fgsea::fgsea(pathways = pathways, stats = ranks, minSize = min_size, maxSize = max_size)
  res <- as.data.table(res)
  res[, leadingEdge := vapply(leadingEdge, paste, "", collapse = ";")]
  res[order(padj, -abs(NES))]
}

# Negative-binomial counts with planted effects, for the positive and null controls.
# effects: named list, one numeric vector of log2FC (length n_genes) per group.
simulate_dds <- function(coldata, n_genes = 4000, effects = list(), seed = 42) {
  set.seed(seed)
  mu0 <- exp(rnorm(n_genes, 5, 1.5))
  disp <- 0.05 + 2 / mu0
  sf <- exp(rnorm(nrow(coldata), 0, 0.2))
  lfc <- matrix(0, n_genes, nrow(coldata))
  for (g in names(effects)) {
    stopifnot(g %in% levels(coldata$group), length(effects[[g]]) == n_genes)
    lfc[, coldata$group == g] <- effects[[g]]
  }
  mu <- outer(mu0, sf) * 2^lfc
  cts <- matrix(rnbinom(length(mu), mu = mu, size = 1 / disp), nrow = n_genes,
                dimnames = list(paste0("gene", seq_len(n_genes)), rownames(coldata)))
  storage.mode(cts) <- "integer"
  DESeqDataSetFromMatrix(cts, coldata, ~ group)
}
