# Reproducibility and Provenance

## Analysis environment

- Ubuntu Linux.
- Python 3.11.18.
- R 4.6.2.
- pandas 2.3.3.
- NumPy 2.4.6.
- SciPy 1.17.1.
- statsmodels 0.15.0.
- edgeR 5.0.0.
- limma 4.0.0.
- GSEApy 1.3.2.
- Matplotlib 3.11.2.
- xlrd 2.0.2.

## Provenance safeguards

The project maintains source accession identifiers,
software environment records, analysis checkpoints,
statistical output tables and SHA256 manifests.

The original discovery repository was preserved without
tracked-file modifications.

## Analysis organization

Phase 0: Original project recovery and audit.

Phase 1: Independent cohort acquisition.

Phase 2: Independent differential expression and
sensitivity analyses.

Phase 3: Cross-cohort replication.

Phase 4: Systems immunology and functional enrichment.

Phase 5: Temporal pathway comparison.

Phase 6A: Complementary longitudinal serological analysis.

Phase 6B: Individual RNA-antibody integration, blocked.

Phase 7: Final result integration, visualization,
documentation and repository preparation.

## Reproducibility status

Internal consistency and stored-file integrity were
audited across the project.

The complete project has not yet been independently
rerun end-to-end in a fresh computing environment.

The original discovery DESeq2 analysis was reused from
audited stored outputs.

Therefore, numerical validation and provenance checks
should not be described as independent end-to-end
computational reproduction.

## Repository preparation

Executable analysis cells, required resources and derived
outputs must be inventoried during final packaging.

Absolute local paths should be replaced or documented
before claiming portable execution.

The two corrected immune pathway figures supersede
their earlier five-pathway versions in the presentation
package.


## Adapted source code

The release candidate includes an output-free analysis
notebook, three independent-cohort R scripts and a
Python dependency specification.

Local project paths and Rscript configuration were
adapted without rerunning the statistical analyses.

Static Python syntax validation does not establish
numerical equivalence or successful end-to-end execution.

Third-party resources must be acquired separately
according to their source terms.
