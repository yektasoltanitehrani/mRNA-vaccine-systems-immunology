# Computational and Statistical Methods

## 1. Discovery analysis

Previously generated DESeq2 results from GSE190001 were
recovered from the original project repository.

The original analysis retained 217 second-dose samples
from 23 participants and used a participant-adjusted
longitudinal design.

The original repository and stored results were audited
without repeating the raw-count discovery analysis.

## 2. Independent cohort

GSE276544 was selected as an independent human
vaccination RNA-seq dataset.

The homologous BNT162b2 cohort contributed 32 second-dose
samples from 10 participants across four sampling times.

Raw count quality control and expression filtering were
performed before TMM normalization.

The final independent analysis retained 16,236 genes.

Differential expression was estimated using limma-voom,
participant fixed effects and empirical Bayes moderation.

## 3. Sensitivity analyses

Independent cohort sensitivity analyses included
complete-pair comparisons and exclusion of one sample
with unusually low sample-level expression correlation.

The main model retained this sample.

## 4. Operational timepoint harmonization

| Window | Discovery | Independent |
|---|---|---|
| Reference | C2D01 | D0 |
| Early | C2D02 | D1 |
| Intermediate | C2D04 | D3 |
| Later | C2D08 | D7 |

These labels represent operational comparisons rather
than independently verified exact elapsed-day equivalence.

## 5. Cross-cohort gene replication

Genes were harmonized using Ensembl identifiers.

The common gene universe contained 10,308 genes.

Differential expression thresholds were:

- Benjamini-Hochberg FDR below 0.05.
- Absolute log2 fold change of at least 1.

Directional replication was evaluated using one-sided
validation probabilities in the discovery-predicted
direction, with multiple-testing correction across
eligible discovery genes.

The robust shared signature required significant,
directionally concordant effects meeting the fold-change
threshold in both cohorts and both independent-cohort
sensitivity analyses.

## 6. Functional annotation

Ensembl release 110 gene annotation was used to obtain
unambiguous gene-symbol mappings.

10,089 of the 10,308 common genes were mapped.

Gene sets were derived from the Hallmark 2020 and
Reactome 2022 Raw Enrichr libraries.

Pathways containing 15 to 500 mapped common genes
were retained for enrichment analysis.

## 7. Over-representation analysis

The ORA query comprised 276 mapped upregulated genes
from the robust shared signature.

The background comprised 10,089 mapped common genes.

A total of 953 pathways were evaluated using
hypergeometric enrichment probabilities.

Benjamini-Hochberg correction across all tested pathways
was used as the principal significance criterion.

## 8. Gene set enrichment analysis

Preranked GSEA was performed independently in each cohort.

Discovery genes were ranked using DESeq2 Wald statistics,
and independent genes using limma moderated t-statistics.

Analyses used:

- GSEApy 1.3.2.
- 1,000 gene-set permutations.
- Seed 42.
- Weight parameter 1.
- A fixed mapped common gene universe.

Operationally conserved pathways required significant
GSEA FDR in both cohorts and concordant NES direction.

This intersection criterion is not formal replicability
FDR control.

## 9. Temporal pathway analysis

The same pathway libraries, gene universe and enrichment
settings were applied to early, intermediate and later
operational sampling windows.

Conserved pathway counts and NES patterns were compared
descriptively across windows.

No formal cross-cohort time interaction model was fitted.

## 10. Complementary serological analysis

Supplementary File S1 supplied 125 observations across
25 recorded full identifiers.

Three antigen-specific Total IgG outcomes were selected:
S1, RBD and S-Trimer.

The designated primary comparison was reported
Day 35 versus Day 21 for S1 IgG.

Paired individual log2 fold changes were analyzed using
two-sided Wilcoxon signed-rank tests.

Matched-pairs rank-biserial effect sizes and 95% percentile
bootstrap intervals based on 10,000 pair resamples
were calculated.

Holm correction was applied across all 12 paired comparisons
as a conservative multiplicity assessment.

Sensitivity analysis excluded four recorded identifiers
with ambiguous numeric suffixes.

Previous infection comparisons used exact label-permutation
Mann-Whitney U tests in the conservative cohort, followed by
Holm correction.

These subgroup comparisons were exploratory and unadjusted.

No missing values were imputed.

No participant-level RNA-antibody linkage was assumed.
