# External replication and exploratory sex-by-disease analysis

**Follow-up analysis | 30 December 2026**

The discovery analysis identified 51 genes in 36 tubulointerstitial samples (13 controls, 23 disease), adjusted for sex. This follow-up evaluates their transferability to an external population and tests whether the disease association differs by sex in the discovery cohort. The [analysis plan](FOLLOWUP_ANALYSIS_PLAN.md) was committed before external expression modeling, after inspection of source metadata. Gene selection, directions and replication rules were not optimized on the external data.

## External cohort

The [GSE104954](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104954) study of European Renal cDNA Bank biopsies comprises 195 tubulointerstitial microarrays across [GPL22945](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL22945) and [GPL24120](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL24120). The discovery study (Si et al., 2009) recruited at Montefiore Medical Center, New York; the external study describes an ERCB cohort. The recruitment networks differ, but participant identity cross-matching is unavailable. GSE104954 is one external cohort, not two; related GEO series share samples and are not counted as additional replications.

The deposited RMA log2 expression matrix uses BrainArray Entrez CDF v19 and source ComBat batch correction. Only batches with living-donor controls were retained in the primary external model. The 21 donors have LD identifiers in the series; this interpretation is also supported by the corresponding earlier sample entry [GSM920052](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM920052), identifying H7-Tub-LD1164 as a healthy living donor. Five tumor-nephrectomy samples and 70 other arrays from disease-only batches were excluded. The resulting 120 arrays have unique study identifiers (21 controls, 99 cases). Sex is not available in the external metadata.

| Batch / platform | Living donor | Renal disease |
| --- | ---: | ---: |
| H5 / GPL24120 | 3 | 60 |
| H7 / GPL22945 | 18 | 39 |
| Total | 21 | 99 |

A limma disease-contra-control model with fixed batch effect was fitted on all 12,074 external genes. Match by Entrez ID to the frozen discovery signature. UNC93B1 and DNMT3L were not mapped on the validation platform, leaving 49 genes. Replication required concordant direction and BH FDR ≤ 0.05 calculated from the 49 targeted tests. This is replication of a disease-associated expression signal, not exact replication of a sex-adjusted effect in histologically confirmed chronic fibrosis.

## Replication results

| Model | Controls | Disease | Direction concordance | Same direction and targeted FDR ≤ 0.05 | Same direction, targeted FDR ≤ 0.05 and abs(log2FC) ≥ 1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Primary: batch-adjusted | 21 | 99 | 46/49 | 33/49 | 5/49 |
| H5 only | 3 | 60 | 43/49 | 2/49 | 2/49 |
| H7 only | 18 | 39 | 46/49 | 34/49 | 5/49 |
| Narrower chronic-nephropathy diagnosis subset | 21 | 37 | 46/49 | 24/49 | 5/49 |

Thirty-three of 49 evaluable genes replicated (67.3%; 33 of the original 51, 64.7%). Thirty-two also pass genome-wide FDR in the external analysis. The correlation between discovery and external log2 fold changes was Spearman ρ = 0.779 (descriptive). The smaller H5 control group restricts precision despite extensive directional agreement. The narrower diagnosis subset is an exploratory sensitivity, not a replacement primary outcome. One MGN title has an explicit SLE diagnosis; the disease grouping follows the deposited diagnosis and this difference is flagged in the audit.

Five genes additionally retained an external absolute log2 fold change ≥ 1: CISH, USP2, QPCT, CFB and IGLL3P. The majority of replicated effects were smaller in the external cohort, which is plausible in a different platform and disease mix. This should not be represented as 51 replicated genes.

![External gene effect concordance](followup_evidence/external_effect_concordance.png)

### Fixed signed expression score

The 49 matched genes were standardized without labels within the external primary cohort, multiplied by the frozen discovery direction and averaged with equal weights. No gene or threshold was trained on the external outcomes. In a sample-level regression adjusting for batch, disease was associated with a higher score (difference +0.811; HC3 robust 95% CI 0.633–0.988; two-sided p = 3.98 × 10^-15; conventional p = 2.31 × 10^-9).

![External score stratified by batch](followup_evidence/external_signature_score.png)

This is a continuous association score and not a diagnostic classifier, a clinical biomarker or a prospective risk model. Its units are standardized within this study; no transferable cutoff has been established.

## Discovery sex-by-disease interaction

The 36 original tubulointerstitial samples were fitted with a four-cell limma model (healthy female n=6, diseased female n=14, healthy male n=7, diseased male n=9). The interaction contrast is (male disease vs control) minus (female disease vs control). For all 12,502 genes, the within-sex effects, moderated confidence intervals and interaction statistics are available.

No gene attained BH FDR ≤0.05 for the interaction (minimum adjusted p=0.978; minimum raw p=0.000608; residual degrees of freedom=32). The smallest unadjusted interaction p corresponds to ITGA3 (male log2FC -0.845; female +0.665; interaction -1.510), but does not survive multiplicity correction. The result does not establish absence of sex-specific biology: the cohort has small cells and limited power. External sex-specific replication is unavailable because sex is not present in the external metadata.

## Reproduction and controls

```bash
Rscript --vanilla scripts/run_revision.R revision-cache results_revision_interaction
Rscript --vanilla scripts/run_external_replication.R revision-cache results_revision_external
Rscript --vanilla scripts/validate_followup.R results_revision_interaction results_revision_external
```

The previous primary discovery results remain identical. Two follow-up discovery runs matched the interaction table, summary and primary table byte-for-byte. Two external runs matched eleven evidence tables by SHA-256. Independent checks recomputed the targeted and interaction BH adjustments, interaction coefficient differences, gene eligibility and sample-level score's HC3 statistic. Source hashes and software details are in the evidence folder. No local clinical patient files were accessed.

- [External summary](followup_evidence/external_replication_summary.tsv)
- [Full targeted primary replication table](followup_evidence/external_gene_results_primary.tsv)
- [External source manifest](followup_evidence/external_source_manifest.tsv)
- [Score statistics](followup_evidence/external_score_summary.tsv)
- [Interaction summary](followup_evidence/sex_interaction_summary.tsv)
- [All interaction statistics](followup_evidence/DE_sex_interaction.tsv)

## Interpretation

The external cohort supports partial, robust directional replication of the discovery signature, strengthening the research portfolio. It does not establish mechanism, causality, longitudinal progression, or clinical utility. External diagnosis heterogeneity, platform differences, the source batch correction, absence of sex and other individual covariates, and differences in control ascertainment remain important limitations. The primary contribution is a transparent, reproducible workflow demonstrating discovery, methodological correction, independent-cohort evaluation, and a formally tested negative interaction result.

Sources: [Si et al., PLoS ONE 2009](https://doi.org/10.1371/journal.pone.0004802); [GSE12682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12682); [GSE104954](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104954).
