# kd-rnaseq

Raw-reads-to-pathways re-analysis of a public siRNA knockdown RNA-seq experiment
(GEO GSE312289: ANGPTL3, PCSK9 and double knockdown in Huh7 cells, 3 replicates per arm).

- `ANALYSIS_PLAN.md`: models, thresholds, the knockdown gate and the published claims under test,
  fixed before the data were downloaded.
- `config/samples.tsv`, `config/runs.tsv`: design and pinned FASTQ manifest (ENA md5).
- `R/kd_functions.R`: all analysis functions. `tests/testthat/`: synthetic positive and null
  controls for those functions.
- `scripts/`: SLURM stages. `bash scripts/run_all.sh` from the repo root submits
  env -> tests -> download -> index -> quant -> de, each waiting for the one before.
- `config/paths.sh` reads site-specific values (cluster paths, SLURM account) from
  `config/paths.local.sh`, which is not tracked. Copy `config/paths.local.sh.example` to set it up.
- `scripts/08_figures.py` renders the figures in `results/figures/` from the result tables.

Pipeline: fastp -> Salmon (GENCODE v47, decoy-aware) -> tximport -> DESeq2 (apeglm) -> fgsea
(MSigDB Hallmark and Reactome). Outputs land in `results/` (`de/`, `pathways/`, `qc/`).

Status (2026-12-09): complete under the per-arm gate (ANALYSIS_PLAN.md, Deviation 1). Tests pass
(job 3660167); DE and pathways ran (job 3660169); tables are in `results/`.
- Knockdown: ANGPTL3 20% and 17% of control remaining (pass); PCSK9 57% and 52% (fail, threshold 50%).
- DE at BH 5% of 17,503 genes: ANGPTL3 1,529; PCSK9 737 and DOUBLE 1,779 (both partial PCSK9
  knockdown); interaction 109. Published counts were 192 / 88 / 219.
- Published claims in ANGPTL3 vs CTRL all reproduced: PCSK9 up, SERPINA1 down, LMAN1 down.
- Pathways (ANGPTL3 vs CTRL only): 11 Hallmark and 30 Reactome sets at 5% FDR.
- Pre-stated PCSK9 prediction: not testable as specified (gate failed).
- Post hoc specificity check (job 3661445, `results/specificity/`): of the 41 significant ANGPTL3
  gene sets, 28 stay significant with the 296 shared genes removed and 7 stay significant against
  the PCSK9 siRNA arm; 5 pass both (E2F targets, interferon alpha, interferon gamma, glycolysis,
  LPL/LIPC lipase complex assembly). Hallmark cholesterol homeostasis passes neither. The
  genome-wide correlation between the two single arms (0.48) is what the shared controls alone
  predict.

## Figures

| | |
|---|---|
| ![PCA](results/figures/fig1_pca.png) | ![Knockdown gate](results/figures/fig2_knockdown_gate.png) |

![Volcano plots](results/figures/fig3_volcano.png)

![Hallmark specificity](results/figures/fig4_hallmark_specificity.png)

In the last figure, "specific" means the set stays significant both with the 296 genes shared by
the two single-knockdown arms removed and in the direct ANGPTL3-siRNA versus PCSK9-siRNA contrast.
That check was added after the main results were seen (ANALYSIS_PLAN.md, "Post hoc analyses").

## Data and licence

This is a re-analysis of published data: GEO GSE312289 (PubMed 42439671). No new data were
generated. Code is released under the MIT licence (`LICENSE`); the sequencing data belong to the
original authors.
