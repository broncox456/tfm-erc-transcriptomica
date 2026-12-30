# Kidney transcriptomics in chronic kidney disease

**Cristian Arias, MD**

MSc in Bioinformatics, Universidad Alfonso X el Sabio, Spain (2026)

Independent reanalysis of human renal microarrays from [GSE12682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12682). The aim is to identify expression differences associated with kidney disease within the tubulointerstitial compartment, while accounting for sex. The repository grew out of my master's thesis and was revised in December 2026.

## Study design

GSE12682 contains 52 arrays from 42 study subjects, profiled on the Affymetrix [GPL571](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL571) platform. The original thesis comparison pooled glomerular and tubulointerstitial controls. In this revision, glomerular controls are excluded from the main contrast because the series has no diseased glomerular comparator.

| Tissue and condition | Male | Female | Total |
| --- | ---: | ---: | ---: |
| Healthy glomeruli (excluded) | 7 | 9 | 16 |
| Healthy tubulointerstitium | 7 | 6 | 13 |
| Diseased tubulointerstitium | 9 | 14 | 23 |
| **Primary analysis** | **16** | **20** | **36** |

The 36 eligible arrays have unique study subject identifiers. The original gcRMA-normalized expression values were log2-transformed. After excluding ambiguous probe annotations, 19,931 of 22,277 probes were summarized into 12,502 Entrez genes by median expression. The primary model uses limma with disease status and sex as covariates.

## Results

The primary comparison identified **51 differentially expressed genes** (35 upregulated, 16 downregulated; Benjamini–Hochberg FDR ≤ 0.05 and absolute log2 fold change ≥ 1). An alternative quantile normalization retained 47 of the 51 genes. Removing the sex adjustment produced 53 genes, including 49 of the primary set.

| Analysis | DEGs | Up | Down | Shared with primary |
| --- | ---: | ---: | ---: | ---: |
| Tubulointerstitium, adjusted for sex | 51 | 35 | 16 | 51 |
| Tubulointerstitium, unadjusted | 53 | 37 | 16 | 49 |
| Tubulointerstitium, quantile sensitivity | 51 | 32 | 19 | 47 |
| Mixed-compartment diagnostic model | 340 | 115 | 225 | 34 |

![Principal component analysis of all arrays and the primary cohort](docs/revision_evidence/PCA_comparison.png)

*Figure 1. The first two principal components separate much of the glomerular and tubulointerstitial tissue signal. Within the primary cohort, disease groups overlap. Color identifies tissue and disease group; shape identifies sex.*

![Volcano plot of the adjusted disease comparison](docs/revision_evidence/volcano_primary.png)

*Figure 2. The sex-adjusted contrast within tubulointerstitium. The horizontal line is the BH FDR threshold; vertical lines mark absolute log2 fold change of 1.*

Several podocyte-associated genes (NPHS1, NPHS2, WT1 and PODXL) lost statistical significance after restricting the analysis to tubulointerstitium. This illustrates the sensitivity of a renal expression signature to tissue composition; it does not imply that these genes lack biological relevance. The revised upregulated set shows enrichment in immune-response processes, including interleukin-6 production and Toll-like receptor signaling. Twenty-six terms pass the global multiplicity correction across the tested GO and KEGG families and directions. These are exploratory associations.

**Tables and methods:** [Significant genes](docs/revision_evidence/DE_significant_primary.tsv) · [Full primary statistics (TSV)](docs/revision_evidence/DE_primary.tsv) · [Sensitivity analyses](docs/revision_evidence/model_comparison.tsv) · [GO and KEGG enrichment](docs/revision_evidence/enrichment_significant.tsv) · [Methodological details](docs/METHODOLOGICAL_REVISION.md) · [Validation report](docs/REVISION_RESULTS.md)

## Reproduce the analysis

The revised workflow was tested with R 4.5.2, limma 3.66.0, matrixStats 1.5.0, digest 0.6.39, AnnotationDbi 1.72.0, org.Hs.eg.db 3.22.0 and GO.db 3.22.0. Run from the repository root after installing compatible R and Bioconductor packages. The commands download the public GEO series and platform annotation to a local cache; the source hashes are checked before analysis.

```bash
Rscript --vanilla scripts/run_revision.R revision-cache results_revision
Rscript --vanilla scripts/run_revision_enrichment.R results_revision revision-cache
Rscript --vanilla scripts/validate_revision.R results_revision
Rscript --vanilla scripts/plot_revision.R results_revision
```

The differential-expression step was run twice, with eight main output tables matching byte for byte. The enrichment results were checked for valid counts, probabilities, and BH corrections. Package versions, source checksums and the cohort breakdown are in [revision_evidence](docs/revision_evidence/). The December 2026 KEGG snapshot was recorded by hash; a later KEGG snapshot may yield different enrichment results. The historical environment lockfile belongs to the original analysis; the revised dependencies are documented separately.

## Interpretation and limitations

This is a small, cross-sectional study of heterogeneous renal disease. The public sample metadata do not support consistent adjustment for age, etiology, severity, medication or batch, and the additive model does not establish sex-specific disease effects. No independent validation cohort, diagnostic prediction or longitudinal analysis was performed. The results are intended to guide further research rather than establish clinical biomarkers, causality or disease progression.

## Version history

The defended thesis, published historical code and 365-gene result remain accessible through [the original repository version](https://github.com/broncox456/tfm-erc-transcriptomica/tree/d71aa1b4e079edcea8acedb5bd2f5e1d8dad82f1). This version documents a distinct methodological reanalysis; it is not a revision of the defended document or a peer-reviewed manuscript. AI-assisted code review and documentation were used for the revision, with numerical results generated and checked in R.

## References

- Si H, Banga RS, Kapitsinou P, et al. Human and Murine Kidneys Show Gender- and Species-Specific Gene Expression Differences in Response to Injury. *PLoS ONE*. 2009;4(3):e4802. [doi:10.1371/journal.pone.0004802](https://doi.org/10.1371/journal.pone.0004802).
- NCBI Gene Expression Omnibus: [GSE12682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12682), [GPL571](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL571).

Code is distributed under the [MIT license](LICENSE). Third-party data and annotations remain subject to their respective terms.
