#!/usr/bin/env Rscript
# Pre-ranked GSEA, only for contrasts whose knockdown gate passed (ANALYSIS_PLAN.md, Deviation 1).
code <- Sys.getenv("KD_CODE"); stopifnot(nzchar(code))
source(file.path(code, "R", "kd_functions.R"))
ref <- Sys.getenv("KD_REF"); res <- Sys.getenv("KD_RESULTS")
de <- file.path(res, "de"); out <- file.path(res, "pathways")
if (!file.exists(file.path(de, "GATE_PASSED"))) stop("knockdown gate has not passed; refusing to run")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
rel <- Sys.getenv("MSIGDB_RELEASE"); stopifnot(nzchar(rel))
gmt <- c(hallmark = file.path(ref, sprintf("h.all.v%s.symbols.gmt", rel)),
         reactome = file.path(ref, sprintf("c2.cp.reactome.v%s.symbols.gmt", rel)))
stopifnot(all(file.exists(gmt)))
sets <- lapply(gmt, fgsea::gmtPathways)

gate <- fread(file.path(de, "gate_by_contrast.csv"))
planned <- c(paste0(ARMS, "_vs_CTRL"), "interaction")
stopifnot(setequal(gate$contrast, planned), is.logical(gate$eligible), !anyNA(gate$eligible))
contrasts <- gate[eligible == TRUE]$contrast
stopifnot(length(contrasts) > 0)
unlink(list.files(out, pattern = "^gsea_.*\\.csv$", full.names = TRUE))  # no stale tables
fwrite(gate[, .(contrast, pathway_analysis = ifelse(eligible, "run",
                 paste0("not run: partial knockdown (", failed_targets, ")")))],
       file.path(out, "contrasts_analysed.csv"))
message("pathway analysis for: ", paste(contrasts, collapse = ", "))
all_res <- rbindlist(lapply(contrasts, function(ct) {
  tab <- fread(file.path(de, paste0(ct, ".csv")))
  rbindlist(lapply(names(sets), function(coll) {
    g <- run_gsea(tab, sets[[coll]])
    g[, `:=`(contrast = ct, collection = coll)]
    fwrite(g, file.path(out, sprintf("gsea_%s_%s.csv", ct, coll)))
    g
  }))
}))
fwrite(all_res[padj < 0.05][order(contrast, collection, padj)], file.path(out, "gsea_significant.csv"))

# the directional prediction stated in ANALYSIS_PLAN.md
ptxt <- "PCSK9 knockdown lowers SREBP2 targets (Hallmark cholesterol homeostasis)"
if ("PCSK9_vs_CTRL" %in% contrasts) {
  p <- all_res[contrast == "PCSK9_vs_CTRL" & pathway == "HALLMARK_CHOLESTEROL_HOMEOSTASIS"]
  if (nrow(p) != 1) stop("HALLMARK_CHOLESTEROL_HOMEOSTASIS not tested in PCSK9_vs_CTRL")
  pred <- data.table(prediction = ptxt, NES = p$NES, padj = p$padj,
                     met = p$NES < 0 & p$padj < 0.05, status = "tested")
} else {
  pred <- data.table(prediction = ptxt, NES = NA_real_, padj = NA_real_, met = NA,
                     status = "not testable as specified: PCSK9 knockdown gate failed")
}
fwrite(pred, file.path(out, "prediction_check.csv"))
print(pred)
print(all_res[padj < 0.05, .N, by = .(contrast, collection)])
message("pathways complete")
