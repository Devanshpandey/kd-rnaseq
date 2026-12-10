# Analysis plan (fixed 2026-12-08, before any read was downloaded)

## Question
What does silencing ANGPTL3, PCSK9, or both do to the transcriptome of Huh7 hepatoma cells, and
do the published claims for this dataset reproduce from the raw reads?

## Pipeline
1. Download 48 paired FASTQ runs from ENA; verify every md5.
2. fastp per lane (adapter and quality trimming); MultiQC across lanes.
3. Salmon (selective alignment, GC-bias correction, library type auto) against GENCODE v47
   transcripts with the GRCh38 primary assembly as decoy; the 4 lanes of a sample are quantified
   together.
4. tximport to gene level; DESeq2.
5. fgsea on MSigDB 2024.1 Hallmark and Reactome sets.

## Sample QC (decided before DE)
- A sample is flagged if its Salmon mapping rate is below 60% or it has under 10 M mapped pairs.
  A3P9_3 has about half the depth of the others (17 M pairs); that alone is not an exclusion.
- PCA on variance-stabilised counts (top 500 genes). A sample is excluded only if it is flagged
  above AND is an outlier on PC1 or PC2 (beyond 3 MAD of its own group is not computable at n = 3,
  so: outside the range of all other samples). Any exclusion is recorded under Deviations.

## Models
- Primary: `~ group`, reference CTRL. Contrasts: ANGPTL3 vs CTRL, PCSK9 vs CTRL, DOUBLE vs CTRL.
- Interaction: `~ siANGPTL3 + siPCSK9 + siANGPTL3:siPCSK9`; the interaction term tests whether
  the double knockdown differs from the sum of the two single knockdowns.
- Sensitivity only: `~ rep + group`, in case replicates were run as paired batches (GEO does not
  say). Reported next to the primary result, never substituted for it.
- Genes with fewer than 10 reads in fewer than 3 samples are removed before fitting.
- Significance: BH-adjusted P < 0.05 within a contrast. Effect sizes: apeglm-shrunken log2FC.

## Gate: knockdown confirmation
ANGPTL3 must be reduced by at least 50% (shrunken log2FC <= -1) with adjusted P < 0.05 in the
ANGPTL3 and DOUBLE arms; the same for PCSK9 in the PCSK9 and DOUBLE arms. If any of the four
checks fails, the DE job exits non-zero and pathway analysis does not run.

## Published claims to test (from the GEO record; paper PubMed 42439671)
| Claim | Test here |
|---|---|
| 192 / 88 / 219 DE genes (ANGPTL3 / PCSK9 / double) of 13,945 | Count at BH 5%. Their method and filters differ (CPM table, t-test), so only the order of magnitude and the ranking of arms are compared. |
| PCSK9 mRNA is induced when ANGPTL3 is silenced | PCSK9 log2FC > 0, adjusted P < 0.05, in ANGPTL3 vs CTRL |
| SERPINA1 (alpha-1 antitrypsin) is suppressed by ANGPTL3 silencing | SERPINA1 log2FC < 0, adjusted P < 0.05, in ANGPTL3 vs CTRL |
| LMAN1 is suppressed by ANGPTL3 silencing | LMAN1 log2FC < 0, adjusted P < 0.05, in ANGPTL3 vs CTRL |

A claim that does not reproduce is reported as such.

## Pathway expectations (stated in advance)
- PCSK9 knockdown raises LDL receptor protein and cellular cholesterol uptake, so SREBP2 targets
  (Hallmark CHOLESTEROL_HOMEOSTASIS) are expected to go DOWN. This is a directional prediction.
- No directional prediction is made for ANGPTL3; its known action is extracellular.

## Known limits
- n = 3 per arm: power is low for small effects. The synthetic test in `tests/` reports the
  recall of this design for a 1.5 log2FC effect.
- One siRNA per target as far as GEO states, so off-target (seed) effects cannot be separated
  from on-target effects. Genes changed in both single-knockdown arms in the same direction are
  listed separately as candidates for a shared transfection or off-target response.
- Huh7 is a hepatoma line; results say nothing direct about primary hepatocytes.

## Deviations

### 1. Per-arm knockdown gate (2026-12-09)
**What the plan said.** If any of the four knockdown checks fails, the DE job exits and pathway
analysis does not run for any arm.

**What happened.** ANGPTL3 passed in both of its arms (20% and 17% of control remaining). PCSK9
failed in both of its arms: 57% remaining in the PCSK9 arm (shrunken log2FC -0.82, adjusted
P 5e-10) and 52% in the DOUBLE arm (log2FC -0.96, adjusted P 3e-14). PCSK9 is significantly
reduced, but by less than the 50% required.

**What changed.** The gate is now applied per contrast. A contrast is eligible for pathway
analysis only if every knockdown check that belongs to it passes. The thresholds (shrunken
log2FC <= -1, adjusted P < 0.05) are unchanged.
- ANGPTL3 vs CTRL: eligible. Pathway analysis runs.
- PCSK9 vs CTRL, DOUBLE vs CTRL and the interaction term: not eligible. Differential expression
  is reported and labelled "partial PCSK9 knockdown"; no pathway analysis is run on them.
- The pre-stated prediction (PCSK9 knockdown lowers Hallmark cholesterol homeostasis) is
  reported as "not testable as specified". It is not counted as met or as failed.

**When and with what knowledge.** Decided after the gate result was known. The three contrast
tables had already been written and had been looked at: the differential-expression counts at
BH 5% (1,529 / 737 / 1,779) and the three single-gene claims in ANGPTL3 vs CTRL. No pathway
result existed for any contrast when the change was made.

**Consequence for interpretation.** Only the ANGPTL3 arm supports claims about what a confirmed
knockdown does. A null result in the PCSK9 arm cannot be read as "PCSK9 loss has no effect".

## Post hoc analyses
Nothing in this section was planned before the data were seen. Results here are exploratory and
are reported as such.

### 1. Specificity of the ANGPTL3-arm pathway signal (2026-12-09)
**Why.** 296 genes are significant and move the same way in both single-knockdown arms. The
ANGPTL3 arm's top gene sets (cell-cycle sets down, interferon and TNF sets up) are of a kind that
an siRNA can produce whatever its target. This was noticed after the pathway results were seen.

**What is done** (`scripts/07_specificity.R`), only for the gene sets already significant in
ANGPTL3 vs CTRL:
- A. Share of each set's leading-edge genes that lie in the 296 shared genes.
- B. GSEA on ANGPTL3 vs CTRL after removing the 296 shared genes.
- C. GSEA on the direct contrast ANGPTL3 siRNA vs PCSK9 siRNA (same model, `~ group`).
- A set is called "specific" if it stays significant (adjusted P < 0.05, same sign) in both B
  and C, "partly shared" if in one, "shared" if in neither.

**Limits.** The two single-arm contrasts use the same three controls, so their test statistics
are correlated (about 0.5) even with no shared biology, and some of the 296 genes are shared by
that route alone. The PCSK9 arm is a partial knockdown, not an inert siRNA: check C also removes
any real effect that ANGPTL3 and PCSK9 silencing have in common, so "shared" does not prove an
artefact. Check C is used only to qualify claims about the ANGPTL3 arm; it makes no claim about
PCSK9 knockdown, which remains ineligible under Deviation 1.
