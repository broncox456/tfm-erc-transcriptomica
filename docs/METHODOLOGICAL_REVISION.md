# Methodological revision of GSE12682 (independent reanalysis)

This is a new reproducibility and methodological sensitivity analysis, not a replacement of the defended thesis or submitted manuscript. The historical source and results in `R/` and `results/` remain unchanged.

## Scientific question
Cross-sectional association between kidney disease and transcript abundance within the **tubulointerstitial compartment** of human kidney tissue. The contrast is not a longitudinal progression analysis or a diagnostic biomarker validation.

## Sources and cohort
- NCBI GEO [GSE12682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12682), [GPL571](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL571), original study [doi:10.1371/journal.pone.0004802](https://doi.org/10.1371/journal.pone.0004802).
- 52 arrays from 42 distinct study subject IDs, with 16 healthy glomerular, 13 healthy tubulointerstitial and 23 diseased tubulointerstitial arrays. Primary cohort: 36 independently identified tubulointerstitial samples. Sex and disease status are taken from explicit accession metadata, never inferred from expression. The 16 glomerular controls have no corresponding diseased glomerular comparator and are excluded from the primary contrast.
- Primary 13 controls (7 male, 6 female), 23 disease (9 male, 14 female). Clinical age, etiology, individual severity, batch and medication are not available as consistently populated sample-level covariates in the series matrix. Residual confounding remains possible.
- NCBI lists source gcRMA preprocessing. Reported positive expression range is 2.1201692 to 123103.12; primary uses log2 of the published linear signal, without repeating across-array normalization. Sensitivity applies quantile normalization within the eligible 36 arrays. Raw CEL preprocessing is not claimed.
- GPL571 GEO annotation dated 2016-08-09: ambiguous/unmapped probes excluded, unique Entrez IDs used for median aggregation. Symbols are labels and may be historical. This annotation differs from the archived analysis, so the comparison with historical genes is not an exact replication. The mixed-compartment diagnostic model uses the same updated mapping and approximate historical transformation; its effect estimates are not valid disease-only results.

## Models and multiplicity
`limma::lmFit` with `~ group + sex`; control and female are reference levels; `groupCKD` estimates the additive disease association, assuming common effect across sexes. Model rank, sample order, unique eligible IDs, finite positive input and expected cohort counts are validated. BH FDR <=0.05 and absolute log2FC >=1 define the reported DEG set. Moderated statistics and confidence intervals are exported; the confidence intervals are not simultaneous or multiplicity adjusted. Unadjusted and quantile-normalized analyses are sensitivity checks, plus mixed-compartment diagnostic comparison (not inferential validation). No cross-sectional association establishes causality or progression. A subsequent [follow-up](FOLLOWUP_RESULTS.md) formally tests sex-by-disease interaction and replicates the frozen gene set in an external cohort. Raw preprocessing and further validation remain future work.

## Reproduction
From the repository root in R 4.5.2:
```sh
Rscript --vanilla scripts/run_revision.R revision-cache results_revision
Rscript --vanilla scripts/run_revision_enrichment.R results_revision revision-cache
```
Use a new output directory to avoid overwriting an earlier run. Dependencies for the differential-expression run: limma, digest, matrixStats. Enrichment: AnnotationDbi, org.Hs.eg.db, GO.db, digest. The revision records input SHA-256 and package versions. Install compatible packages explicitly, not through automatic package installation or mutation of the historical lockfile. The GEO source checksums are pinned; changed upstream files require review. KEGG is versioned by downloaded-file hash and date; cache the exact files locally for reruns, subject to KEGG terms. The GO and KEGG tables use the tested genes annotated to each database family as background, test terms of size 10–500, separate up and down genes, and report BH adjustment within each family/direction and across all tests. Pathway findings are hypothesis-generating.

## Scope and publication
The archived thesis had 365 reported DEGs, using the mixed tissue comparison. Do not replace that number or the submitted paper without scientific review. This branch does not revise the manuscript, claim replication, or update the original thesis. Complete run outputs are generated separately and ignored by Git. Selected gene-level statistics, enrichment results and aggregate evidence are available in the release. The source data are public, not clinical records from local hospitals. The December 2026 repository release is a portfolio reanalysis, not a peer-reviewed manuscript.


## Verified execution
See [revision results and figures](REVISION_RESULTS.md). Validate: Rscript --vanilla scripts/validate_revision.R results_revision results_revision_repro
