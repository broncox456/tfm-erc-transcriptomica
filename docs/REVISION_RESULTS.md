# Verified revision results (2026-12-30)

## Cohort and differential expression
- 52 arrays, 42 distinct study subject identifiers. Primary: 36 tubulointerstitial arrays from 36 distinct IDs (13 controls, 23 CKD).
- 22,277 probes; 19,931 unambiguous probes; 12,502 Entrez-gene aggregates.
- Primary limma model `~ group + sex`: **51 DEGs** (35 up, 16 down), FDR <=0.05 and |log2FC| >=1. Unadjusted sensitivity: 53, 49 shared with primary; quantile sensitivity: 51, 47 shared.
- The mixed-compartment diagnostic reanalysis has 340 DEGs (115 up, 225 down); only 34 overlap the primary result. The historic thesis had 365; of 328 uniquely comparable historical symbols, 32 remain significant in the same direction. Neither mixed-compartment number can be interpreted as a disease-only contrast.
- Examples: NPHS1 (mixed log2FC -3.15, FDR 6.87e-5; primary -0.44, FDR 0.363); NPHS2 (-3.52, 8.25e-5; primary -1.19, 0.537); WT1 and PODXL similarly lose significance. This demonstrates dependency on cohort design, not absence of biological relevance.
- Examples of primary DEGs: PTPRC (+3.32, FDR 0.00172), UNC93B1 (+1.10, FDR 0.00168), DNAJC28 (-1.01, FDR 0.00168).

## Enrichment
FDR correction within families and directions gives 34 GO biological-process, 1 GO molecular-function and 4 KEGG terms for upregulated genes; none for downregulated genes. After correction over all tested families and directions, 26 terms pass FDR <=0.05. Prominent GO signals relate to IL-6 production, Toll-like receptor signaling, IL-12 regulation and immune response. This is an association-generating result, not validation of pathways or mechanism. GO terms are overlapping and not independent findings.

## Verification
R 4.5.2, limma 3.66.0, matrixStats 1.5.0, digest 0.6.39; GO.db and org.Hs.eg.db 3.22.0. Two independent runs of the optimized entry point produced identical SHA-256 hashes of eight primary and sensitivity tables, including the full differential-expression tables. `scripts/validate_revision.R` passed for cohort, gene counts, signatures, enrichment p-value and BH recomputation, and cross-run hashes. The source files are identified by URL and SHA-256, including live KEGG snapshots. A second run of the enrichment was not performed; the first run's statistics and adjustment were independently validated.

## Review decision
The historical thesis, results and manuscript remain intact; this branch is a candidate independent correction. Before making the revised scientific conclusions public, assess implications for any manuscript and evaluate validation cohorts and interaction/clinical covariates. No causal or longitudinal progression claims.

## Figures and selected evidence
![PCA all arrays](revision_evidence/PCA_all_arrays.png)
![PCA primary cohort](revision_evidence/PCA_primary.png)
![Volcano primary](revision_evidence/volcano_primary.png)

See the aggregate model, cohort and enrichment tables in `docs/revision_evidence/`. Complete run outputs are saved locally in `results_revision_fast/`.
