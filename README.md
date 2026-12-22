# Cross-Cohort Systems Immunology of Longitudinal Human Immune Responses to mRNA Vaccination: Conserved Early Transcriptional Signatures and Temporal Divergence

**Author:** Yekta Soltani Tehrani

**Project type:** Independent secondary analysis of
publicly available human vaccination datasets.

## Overview

This project investigates the reproducibility and temporal
organization of systemic transcriptional responses following
mRNA vaccination using two publicly available longitudinal
RNA-sequencing cohorts.

It extends an earlier single-cohort transcriptomic project
through independent replication, sensitivity analysis,
functional enrichment, temporal pathway analysis, and a
complementary longitudinal serological investigation.

## Research questions

1. Which early transcriptional responses are reproducible
   across independent vaccination cohorts?
2. Which immune pathways show conserved enrichment?
3. How does cross-cohort agreement change across later
   sampling windows?
4. What longitudinal antigen-specific antibody responses
   are observed in the available serological data?

## Datasets

| Dataset | Role | Participants | Analyzed RNA-seq samples |
|---|---|---:|---:|
| GSE190001 | Discovery | 23 | 217 |
| GSE276544 | Independent replication | 10 | 32 |

The transcriptomic analysis focuses on the second vaccine dose.

Supplementary File S1 of the discovery publication provides
125 serological observations across 25 recorded full identifiers.
These identifiers do not necessarily represent 25 distinct
individuals.

## Key findings

- 10,308 jointly tested genes across both cohorts.
- 336 directionally replicated early-response genes.
- 291 robust shared differentially expressed genes.
- 290 robust genes increased and one decreased.
- 138 conserved early pathway enrichments.
- 58 pathways supported by both ORA and GSEA.
- 12 robust paired antibody comparisons.
- Four exploratory infection-history comparisons remained
  significant after Holm correction.

## Cross-cohort transcriptional concordance

![Gene concordance](figures/Figure_1_Cross_cohort_gene_concordance.png)

Early gene-level effect estimates showed a Pearson
correlation of approximately 0.844 across cohorts.

## Conserved immune pathways

![Immune pathways](figures/Figure_2_Conserved_immune_pathways.png)

| Pathway | Discovery NES | Independent NES |
|---|---:|---:|
| IFN-gamma response | 3.198 | 2.866 |
| IFN-alpha response | 3.162 | 2.888 |
| IL6-JAK-STAT3 signaling | 2.528 | 2.293 |
| Inflammatory response | 2.449 | 2.276 |
| TNF-alpha / NF-kB signaling | 2.287 | 2.117 |
| Complement | 2.312 | 1.979 |

## Temporal pathway dynamics

![Temporal conservation](figures/Figure_3_Temporal_pathway_conservation.png)

| Window | Conserved | Positive | Negative | Opposite |
|---|---:|---:|---:|---:|
| Early | 138 | 113 | 25 | 0 |
| Intermediate | 8 | 8 | 0 | 4 |
| Later | 3 | 3 | 0 | 41 |

![Immune pathway dynamics](figures/Figure_4_Temporal_immune_pathway_dynamics.png)

The sampling windows are operationally aligned across
studies. Exact elapsed-day equivalence in the discovery
cohort remains incompletely documented.

## Complementary humoral immunity

![Humoral response](figures/Figure_5_Complementary_humoral_response.png)

S1 Total IgG increased approximately
5.51-fold between reported sampling
days 21 and 35 among 19 exact-ID pairs.

The result remained robust after conservative identifier
exclusions.

No participant-level RNA-antibody association was performed
because a verified identifier cross-reference could not
be established.

## Computational workflow

- Recovery and audit of the previous discovery analysis.
- Independent RNA-seq cohort acquisition and QC.
- TMM normalization and participant-adjusted limma-voom.
- Differential expression sensitivity analysis.
- Cross-cohort gene-level replication.
- Ensembl-based gene annotation.
- ORA and preranked GSEA.
- Temporal pathway comparison.
- Standalone paired serological analysis.
- Final result validation and documentation.

## Documentation

- [Scientific report](Scientific_Report.md)
- [Methods](Methods.md)
- [Scientific limitations](Limitations.md)
- [Figure legends](Figure_Legends.md)
- [Data availability](Data_Availability.md)
- [Reproducibility](Reproducibility.md)

## Interpretation

This project provides computational evidence for a
reproducible early transcriptional response to mRNA
vaccination, including conserved interferon-associated
and inflammatory enrichment.

The results do not establish causal immune mechanisms,
clinical protection, vaccine efficacy, or predictive
biomarkers.

The original discovery outputs were recovered and audited,
not independently rerun from raw counts in this extension.


## Analysis code

The extension analysis code is provided in
[code/](code/README.md).

- [Analysis notebook](code/Analysis_workflow.ipynb)
- [Python dependencies](code/requirements.txt)

Three R scripts document independent-cohort quality
control, differential expression and sensitivity analyses.

The notebook has been adapted for configurable local
execution and screened for direct dependencies on
unrelated research projects.

The adapted notebook has not been rerun end-to-end.
It should therefore be interpreted as a documented
analysis workflow rather than a fully verified portable
pipeline.

## Source attribution

See [Source Attribution and Third-Party Resources](ATTRIBUTION.md) for original study credits, resource acknowledgments and source terms.
