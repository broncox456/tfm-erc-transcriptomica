# Validate completed revision outputs without reading historical clinical data.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=1)
p<-args[1]
read_tsv<-function(n) read.delim(file.path(p,n),check.names=FALSE)
m<-read_tsv("cohort_manifest.tsv")
stopifnot(nrow(m)==52,sum(m$included_primary)==36,
          length(unique(m$subject))==42,
          !anyDuplicated(m$subject[m$included_primary]),
          all(m$compartment[m$included_primary]=="tubulointerstitial"),
          sum(m$group[m$included_primary]=="Control")==13,
          sum(m$group[m$included_primary]=="CKD")==23)
de<-read_tsv("DE_primary.tsv")
stopifnot(nrow(de)==12502,!anyDuplicated(de$entrez),
          all(is.finite(de$logFC)),all(de$adj.P.Val>=0 & de$adj.P.Val<=1),
          all(de$significant == (de$adj.P.Val<=0.05 & abs(de$logFC)>=1)),
          sum(de$significant)==51,sum(de$significant & de$logFC>0)==35,
          sum(de$significant & de$logFC<0)==16)
models<-read_tsv("model_comparison.tsv")
stopifnot(identical(models$DEG,c(51L,53L,51L,340L)),
          identical(models$overlap_primary,c(51L,49L,47L,34L)))
h<-read_tsv("historical_summary.tsv")
stopifnot(h$historical_DEG==365,h$retained_significance==32,h$same_direction_retained==32)
if(file.exists(file.path(p,"enrichment_all.tsv"))){
  e<-read_tsv("enrichment_all.tsv")
  stopifnot(nrow(e)>0,all(e$overlap<=e$selected_annotated),
            all(e$term_size<=e$universe_annotated),
            all(e$p>=0 & e$p<=1),all(e$FDR>=0 & e$FDR<=1),
            all(e$FDR_global>=0 & e$FDR_global<=1))
  for(keys in split(seq_len(nrow(e)),interaction(e$family,e$direction)))
    stopifnot(isTRUE(all.equal(e$FDR[keys],p.adjust(e$p[keys],"BH"),tolerance=1e-12)))
  stopifnot(isTRUE(all.equal(e$FDR_global,p.adjust(e$p,"BH"),tolerance=1e-12)))
}
if(length(args)>1){
 stopifnot(requireNamespace("digest",quietly=TRUE))
 for(n in c("DE_primary.tsv","DE_unadjusted.tsv","DE_quantile.tsv","DE_mixed_compartment_diagnostic.tsv","model_comparison.tsv","historical_summary.tsv","cohort_counts.tsv","gene_mapping.tsv")){
  stopifnot(identical(digest::digest(file=file.path(p,n),algo="sha256"),digest::digest(file=file.path(args[2],n),algo="sha256")))
 }
}
cat("REVISION_VALIDATION_PASSED\n")
