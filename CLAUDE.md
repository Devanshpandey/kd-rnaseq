# kd-rnaseq — project instructions

Re-analysis of a public siRNA knockdown RNA-seq experiment, from raw reads to differential
expression and pathway analysis. Purpose: hands-on practice with the target-validation workflow
(QC, quantification, knockdown confirmation, DE, pathways), done to the same standard as the
genetics projects. Read `ANALYSIS_PLAN.md` before changing any analysis choice.

## Data
- GEO GSE312289 (PubMed 42439671): Huh7 cells, 48 h siRNA; scramble, ANGPTL3, PCSK9, double;
  3 replicates each; paired-end NextSeq 550, 4 lanes per sample (48 runs, 32 GB).
- `config/samples.tsv` is the single source of truth for the design. `config/runs.tsv` pins every
  FASTQ URL with its ENA md5. Nothing downstream hardcodes a sample name.
- Public data only. No UK Biobank or other controlled data belongs in this folder.

## Layout
- Cluster locations (code, scratch data, environment, SLURM account) are set in the untracked
  `config/paths.local.sh`. Scratch is purged: copy `results/` back to the code directory.
- `R/kd_functions.R` holds every function the analysis uses; scripts only call them, so the tests
  exercise the same code as the real run.

## Rules
- All compute runs on TACC through SLURM, tests included. Never on the Mac, never on a login node.
  Rendering figures on the Mac from result tables is allowed.
- `sbatch` from the repo root (scripts resolve `config/paths.sh` from `$SLURM_SUBMIT_DIR`).
- The analysis plan is fixed before the data are examined. A change made after seeing results goes
  in `ANALYSIS_PLAN.md` under "Deviations" with the date and the reason.
- Knockdown confirmation is a gate, applied per contrast (Deviation 1 in `ANALYSIS_PLAN.md`). A
  contrast whose target is not reduced by at least 50% gets no pathway analysis and is labelled
  as a partial knockdown wherever it is reported. If no contrast passes, the run stops.
- The test suite must pass before the real DE job runs (`run_all.sh` enforces this by dependency).
- A failed download, md5 mismatch, missing sample or missing gene is a hard error. No silent
  fallback, no `|| true`, no `try()` around analysis steps.
- Fixed seed 42. Reference level of every factor is set explicitly (CTRL, "no"); positive log2FC
  always means higher in the knockdown arm.
- Report shrunken log2FC (apeglm) for effect sizes; rank genes for GSEA by the unshrunken Wald
  statistic. Multiple testing: Benjamini-Hochberg at 5% within each contrast.
- Plots as PNG (300 dpi) and PDF. Logs in `logs/`.
- Do not describe this project as wet-lab or as original data. It is a re-analysis of published
  data; the published numbers it is compared with are in `ANALYSIS_PLAN.md`.
