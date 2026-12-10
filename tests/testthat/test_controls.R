# Synthetic positive and null controls for the same functions the real run calls.
source(testthat::test_path("..", "..", "R", "kd_functions.R"))
root <- testthat::test_path("..", "..")
coldata <- read_samples(file.path(root, "config", "samples.tsv"))
n <- 4000
gene_map <- data.table(gene_id = paste0("gene", seq_len(n)), symbol = paste0("SYM", seq_len(n)))

test_that("null control: no planted effect gives almost no discoveries", {
  fit <- fit_model(simulate_dds(coldata, n, seed = 1))
  for (arm in ARMS) {
    tab <- contrast_vs_ctrl(fit, arm, shrink = FALSE)
    expect_lte(sum(tab$padj < 0.05, na.rm = TRUE), 5)
  }
  expect_lte(sum(interaction_table(simulate_dds(coldata, n, seed = 1))$padj < 0.05, na.rm = TRUE), 5)
})

# Planted: 200 genes up and 200 down by 1.5 log2FC in the ANGPTL3 arm only.
eff <- numeric(n); eff[1:200] <- 1.5; eff[201:400] <- -1.5
dds_pos <- simulate_dds(coldata, n, effects = list(ANGPTL3 = eff), seed = 2)
fit_pos <- fit_model(dds_pos)

test_that("positive control: planted effects are found, with the right sign, in the right arm", {
  tab <- contrast_vs_ctrl(fit_pos, "ANGPTL3")
  tab[, idx := as.integer(sub("gene", "", gene_id))]
  hit <- tab[!is.na(padj) & padj < 0.05]
  recall <- mean(tab[idx <= 400, !is.na(padj) & padj < 0.05])
  fdp <- mean(hit$idx > 400)
  message(sprintf("n=3 per arm, |log2FC|=1.5: recall %.2f, false discovery proportion %.3f",
                  recall, fdp))
  expect_gt(recall, 0.5)
  expect_lt(fdp, 0.10)
  expect_gt(mean(sign(hit[idx <= 400]$log2FC) == sign(eff[hit[idx <= 400]$idx])), 0.99)
  other <- contrast_vs_ctrl(fit_pos, "PCSK9", shrink = FALSE)
  expect_lte(sum(other$padj < 0.05, na.rm = TRUE), 5)
})

test_that("shrinkage keeps direction and does not inflate effects", {
  tab <- contrast_vs_ctrl(fit_pos, "ANGPTL3")
  sig <- tab[!is.na(padj) & padj < 0.05]
  expect_true(all(sign(sig$log2FC) == sign(sig$log2FC_mle)))
  expect_lte(median(abs(tab$log2FC)), median(abs(tab$log2FC_mle), na.rm = TRUE))
})

test_that("knockdown gate passes a real knockdown, fails an absent one, errors on a missing gene", {
  e <- numeric(n); e[1] <- -2.5
  d <- simulate_dds(coldata, n, effects = list(ANGPTL3 = e), seed = 3)
  # Genes 1 and 2 are redrawn as well-expressed genes (mean 2,000 reads), gene 1 cut 5.7-fold
  # in the ANGPTL3 arm. Adding a constant to the counts instead would dilute the knockdown.
  cts <- counts(d); set.seed(31)
  kd <- ifelse(coldata$group == "ANGPTL3", 2^-2.5, 1)
  cts[1, ] <- as.integer(rnbinom(nrow(coldata), mu = 2000 * kd, size = 20))
  cts[2, ] <- as.integer(rnbinom(nrow(coldata), mu = 2000, size = 20))
  d <- DESeqDataSetFromMatrix(cts, coldata, ~ group)
  tabs <- list(ANGPTL3_vs_CTRL = add_symbols(contrast_vs_ctrl(fit_model(d), "ANGPTL3"), gene_map))
  ok <- knockdown_check(tabs, data.frame(contrast = "ANGPTL3_vs_CTRL", target = "SYM1"))
  expect_true(ok$pass)
  expect_lt(ok$pct_remaining, 50)
  no <- knockdown_check(tabs, data.frame(contrast = "ANGPTL3_vs_CTRL", target = "SYM2"))
  expect_false(no$pass)
  expect_error(knockdown_check(tabs, data.frame(contrast = "ANGPTL3_vs_CTRL", target = "NOPE")),
               "0 rows")
  expect_error(knockdown_check(tabs, data.frame(contrast = "PCSK9_vs_CTRL", target = "SYM1")),
               "no table")
})

test_that("interaction test finds a planted non-additive effect and not an additive one", {
  add <- numeric(n); add[1:100] <- 1.5            # same effect in ANGPTL3 and DOUBLE: additive
  syn <- add; syn[101:200] <- 2                   # extra effect only in DOUBLE: interaction
  d <- simulate_dds(coldata, n, effects = list(ANGPTL3 = add, DOUBLE = syn), seed = 4)
  it <- interaction_table(d)
  it[, idx := as.integer(sub("gene", "", gene_id))]
  sig <- it[!is.na(padj) & padj < 0.05]
  expect_gt(sum(sig$idx %in% 101:200), 30)
  expect_lte(sum(sig$idx %in% 1:100), 5)
  expect_true(all(sig[idx %in% 101:200]$log2FC_mle > 0))
})

test_that("GSEA recovers a planted gene set with the right sign and ignores a random one", {
  tab <- add_symbols(contrast_vs_ctrl(fit_pos, "ANGPTL3", shrink = FALSE), gene_map)
  set.seed(5)
  sets <- list(PLANTED_UP = paste0("SYM", 1:60), PLANTED_DOWN = paste0("SYM", 201:260),
               RANDOM = paste0("SYM", sample(401:n, 60)))
  g <- run_gsea(tab, sets)
  expect_true(g[pathway == "PLANTED_UP", NES > 0 & padj < 0.05])
  expect_true(g[pathway == "PLANTED_DOWN", NES < 0 & padj < 0.05])
  expect_true(g[pathway == "RANDOM", padj > 0.05])
})

test_that("per-contrast gate: a contrast is eligible only if all of its checks pass", {
  kd <- data.table(contrast = c("ANGPTL3_vs_CTRL", "DOUBLE_vs_CTRL", "PCSK9_vs_CTRL", "DOUBLE_vs_CTRL"),
                   target = c("ANGPTL3", "ANGPTL3", "PCSK9", "PCSK9"),
                   pass = c(TRUE, TRUE, FALSE, FALSE))
  g <- gate_by_contrast(kd)
  expect_setequal(g$contrast, c("ANGPTL3_vs_CTRL", "PCSK9_vs_CTRL", "DOUBLE_vs_CTRL", "interaction"))
  expect_true(g[contrast == "ANGPTL3_vs_CTRL"]$eligible)
  expect_false(g[contrast == "PCSK9_vs_CTRL"]$eligible)
  expect_false(g[contrast == "DOUBLE_vs_CTRL"]$eligible)      # one of its two checks failed
  expect_false(g[contrast == "interaction"]$eligible)         # inherits from DOUBLE
  expect_equal(g[contrast == "DOUBLE_vs_CTRL"]$failed_targets, "PCSK9")
  all_ok <- gate_by_contrast(copy(kd)[, pass := TRUE])
  expect_true(all(all_ok$eligible))
  expect_error(gate_by_contrast(copy(kd)[, pass := NA]))
  expect_error(gate_by_contrast(kd[contrast != "DOUBLE_vs_CTRL"]), "dependency")
})
