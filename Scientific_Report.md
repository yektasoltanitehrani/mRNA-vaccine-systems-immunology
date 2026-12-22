# Cross-Cohort Systems Immunology of Longitudinal Human Immune Responses to mRNA Vaccination: Conserved Early Transcriptional Signatures and Temporal Divergence

**Author:** Yekta Soltani Tehrani

## Abstract

### Background

Understanding reproducible molecular responses to mRNA
vaccination requires distinguishing conserved immune
signatures from cohort-specific observations.

### Objective

To characterize cross-cohort reproducibility, functional
organization and temporal dynamics of human transcriptional
responses following the second dose of mRNA vaccination,
with complementary analysis of longitudinal humoral responses.

### Methods

Previously generated discovery results from GSE190001
were integrated with an independent participant-adjusted
limma-voom analysis of GSE276544.

Gene-level directional replication, sensitivity analyses,
over-representation analysis and preranked GSEA were used
to characterize conserved early responses.

Later sampling windows were compared descriptively.

Public supplementary antibody measurements were analyzed
separately using paired nonparametric statistical methods.

### Results

Among 10,308 common genes, 336 showed directional
replication and 291 met the robust shared DEG criteria.

The early response was predominantly upregulated and
included strong interferon-associated enrichment.

ORA identified 81 significant pathways. Independent
cohort GSEA comparisons identified 138 conserved early
pathways, including 58 positive pathways with complementary
ORA support.

Conserved pathway counts decreased from 138 in the early
window to eight and three in later windows.

All 12 paired serological comparisons remained significant
after Holm correction and conservative identifier exclusions.

The primary S1 IgG response increased approximately
5.51-fold between reported days 21 and 35.

### Conclusions

The results support a reproducible early transcriptional
response involving interferon-associated and inflammatory
gene sets, followed by lower cross-cohort agreement
at subsequent sampling windows.

The complementary serological results characterize
humoral response dynamics but do not establish a direct
individual-level transcriptome-antibody association.

## 1. Introduction

mRNA vaccination induces molecular changes associated with
innate immune recognition, inflammatory signaling and
subsequent adaptive immune responses.

Longitudinal transcriptomic datasets permit investigation
of these responses while accounting for repeated
measurements within individuals.

However, single-cohort analyses may capture cohort-specific
variation related to participant characteristics,
experimental procedures and sampling schedules.

This project therefore extends an earlier single-cohort
analysis through independent replication and complementary
systems immunology approaches.

## 2. Materials and Methods

The detailed computational and statistical workflow is
provided in Methods.md.

## 3. Results

### 3.1 Cohort composition

The discovery analysis included 217 retained second-dose
samples from 23 participants.

The independent analysis included 32 second-dose
samples from 10 participants.

The cohorts were analyzed separately and were not pooled
at the raw-count level.

### 3.2 Gene-level reproducibility

Of 10,308 jointly tested genes, 336 met the directional
replication criterion.

A more stringent intersection across both cohorts and
independent-cohort sensitivity analyses identified
291 robust shared DEGs, including 290 upregulated genes
and one downregulated gene.

The early gene-level effect correlation was approximately
0.844.

### 3.3 Functional organization

Of the 290 robust upregulated genes, 276 could be mapped
for ORA.

Using 10,089 mapped common genes as the background,
81 of 953 pathways were significant after global
Benjamini-Hochberg correction.

Cross-cohort GSEA identified 138 conserved early pathways:
113 with positive NES and 25 with negative NES.

Fifty-eight positive pathways also had ORA support.

Selected immune pathway enrichment scores:

| Pathway | Discovery NES | Independent NES |
|---|---:|---:|
| IFN-gamma response | 3.198 | 2.866 |
| IFN-alpha response | 3.162 | 2.888 |
| IL6-JAK-STAT3 signaling | 2.528 | 2.293 |
| Inflammatory response | 2.449 | 2.276 |
| TNF-alpha / NF-kB signaling | 2.287 | 2.117 |
| Complement | 2.312 | 1.979 |

### 3.4 Temporal organization

| Window | Conserved | Positive | Negative | Opposite |
|---|---:|---:|---:|---:|
| Early | 138 | 113 | 25 | 0 |
| Intermediate | 8 | 8 | 0 | 4 |
| Later | 3 | 3 | 0 | 41 |

The number of pathways meeting the operational
conservation criterion decreased at later sampling windows.

In contrast, pathways with significant opposite enrichment
directions became more frequent.

Interferon-associated pathways showed positive early and
intermediate NES values across both cohorts.

These patterns describe cross-cohort enrichment agreement
and do not constitute direct measurements of cytokine
activity or proof of immune pathway activation.

### 3.5 Longitudinal humoral responses

A total of 125 serological records were analyzed
using three antigen-specific Total IgG measurements.

All 12 paired comparisons remained significant after
Holm correction.

The designated primary S1 IgG comparison included
19 exact-ID pairs.

- Median individual fold change: 5.5107.
- Bootstrap 95% fold-change interval:
  3.89 to
  7.47.
- Global Holm-adjusted P: 4.196e-05.
- Rank-biserial effect size: 1.00.

All 19 pairs showed an increase.

After excluding ambiguous identifiers, the corresponding
18-pair result retained an approximately 5.51-fold increase.

Eleven of twelve conservative sensitivity sign tests
were significant after Holm correction.

### 3.6 Previous infection

Four of twelve exploratory infection-history comparisons
remained significant after Holm correction.

For S1 IgG at reported Day 35 versus Day 21,
previously infected individuals showed a smaller relative
increase but higher median antibody measurements at both
sampling times.

This finding may reflect baseline antibody differences.
It does not establish an independent causal effect of
previous infection.

## 4. Discussion

The main contribution is the identification of a robust
early transcriptional signature across two independent
vaccination studies.

The agreement between gene-level replication and
functional enrichment supports the reproducibility of
interferon-associated and inflammatory transcriptional
responses.

However, RNA expression and gene set enrichment are
indirect indicators of biological processes.

The reduced pathway agreement at later sampling windows
may reflect differences in temporal responses, participant
composition, statistical power and experimental design.

Because exact discovery elapsed-day equivalence remains
incompletely documented, these comparisons are interpreted
as operational sampling windows rather than precisely
matched biological timepoints.

The complementary antibody analysis demonstrates
longitudinal changes in reported antigen-specific IgG
measurements.

Although both transcriptomic and humoral analyses are
biologically relevant to vaccination, they were not
linked at the individual level.

## 5. Limitations

The major limitations are:

- The discovery analysis was recovered and audited rather
  than independently rerun from raw counts.
- Exact discovery timepoint alignment is incompletely verified.
- Cohorts differ in design and participant characteristics.
- Pathway overlap and gene dependence affect enrichment inference.
- GSEA conservation is an operational intersection criterion.
- No formal cross-cohort temporal interaction test was performed.
- Serological participant linkage remains unresolved.
- Antibody measurement normalization requires clarification.
- Previous infection subgroup comparisons are unadjusted.
- The analysis was not preregistered.

See Limitations.md for additional documentation.

## 6. Conclusion

This independent secondary analysis identifies conserved
early transcriptional responses to mRNA vaccination
through cross-cohort replication, sensitivity assessment
and functional enrichment.

It also characterizes changes in pathway agreement
across later sampling windows and provides a complementary
longitudinal analysis of humoral responses.

The results support further investigation of reproducible
vaccine-associated immune signatures but do not establish
clinical protection, causal mechanisms or predictive biomarkers.
