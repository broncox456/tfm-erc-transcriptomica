# Independent methodological revision. Historical thesis scripts and results are unchanged.
# Run at repo root: Rscript --vanilla scripts/run_revision.R [cache_dir] [output_dir]
main <- function() {
  args <- commandArgs(trailingOnly=TRUE)
  cache <- if(length(args)>=1) args[1] else "revision-cache"
  out <- if(length(args)>=2) args[2] else "results_revision"
  if (file.exists(out) && length(list.files(out, all.files=TRUE, no..=TRUE))) stop("Output exists and is not empty; choose a new directory.")
  dir.create(cache, recursive=TRUE, showWarnings=FALSE)
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  options(timeout=180)
  urls <- c(matrix="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE12nnn/GSE12682/matrix/GSE12682_series_matrix.txt.gz",
            annotation="https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL571/annot/GPL571.annot.gz")
  paths <- file.path(cache, basename(urls)); names(paths)<-names(urls)
  for (i in seq_along(paths)) if(!file.exists(paths[i])) {
    tmp<-paste0(paths[i],".part")
    download.file(urls[i],tmp,mode="wb")
    if(!file.rename(tmp,paths[i])) stop("Unable to save source")
  }
  suppressPackageStartupMessages(library(limma))
  if(!requireNamespace("digest",quietly=TRUE)) stop("Install digest for source hashes.")
  hashes<-vapply(paths,function(p)digest::digest(file=p,algo="sha256"),"")
  expected<-c(matrix="7b7b163b4b609c5562841c9162987014141af1531b83017a3d601ed235c34378",annotation="9f5a482f9f3d478b47fc80124600319e569f1e9ab447f3f256d61b1fbacce4fa")
  if(!identical(unname(hashes),unname(expected))) stop("Source checksum changed. Audit upstream changes before analysis.")
  write_tsv<-function(x,name)write.table(x,file.path(out,name),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
  write_tsv(data.frame(source=names(urls),url=unname(urls),sha256=unname(hashes)),"source_manifest.tsv")
  l<-readLines(gzfile(paths["matrix"]),warn=FALSE)
  sample_field<-function(key,n=1L){
    rows<-grep(paste0("^",key,"\\t"),l,value=TRUE)
    if(length(rows)<n)stop("Missing metadata: ", key)
    s<-strsplit(rows[n],"\t",fixed=TRUE)[[1]][-1]
    gsub('^"|"$',"",s)
  }
  sample<-sample_field("!Sample_geo_accession")
  title<-sample_field("!Sample_title")
  source<-sample_field("!Sample_source_name_ch1")
  hist<-sample_field("!Sample_characteristics_ch1",1)
  sex<-sample_field("!Sample_characteristics_ch1",2)
  platform<-sample_field("!Sample_platform_id")
  processing<-sample_field("!Sample_data_processing")
  if(length(unique(processing))!=1 || !grepl("gcRMA",processing[1],fixed=TRUE)) stop("Unexpected expression preprocessing")
  stopifnot(length(sample)==52, !anyDuplicated(sample), all(platform=="GPL571"),
            all(hist %in% c("Healthy glomeruli","Healthy tubulointerstitium","Diseased tubulointerstitium")),
            all(sex %in% c("Male","Female")),all(startsWith(title,paste0(sex," "))),
            all(grepl("^Human kidney sample No\\.[0-9]+$",source)))
  subject<-sub("^Human kidney sample No\\.","",source)
  compartment<-ifelse(hist=="Healthy glomeruli","glomerular","tubulointerstitial")
  group<-ifelse(hist=="Diseased tubulointerstitium","CKD","Control")
  meta<-data.frame(sample,subject,compartment,group,sex,hist,platform,title,stringsAsFactors=FALSE)
  meta$included_primary<-meta$compartment=="tubulointerstitial"
  meta$exclusion_reason<-ifelse(meta$included_primary,"","Glomerular control; no diseased glomerular comparator")
  primary<-meta[meta$included_primary,]
  stopifnot(nrow(primary)==36, !anyDuplicated(primary$subject),sum(primary$group=="CKD")==23,sum(primary$group=="Control")==13,
            length(unique(meta$subject))==42)
  write_tsv(meta,"cohort_manifest.tsv")
  write_tsv(as.data.frame(with(meta,table(compartment,group,sex))),"cohort_counts.tsv")
  start<-match("!series_matrix_table_begin",l); end<-match("!series_matrix_table_end",l)
  stopifnot(!is.na(start),!is.na(end),start<end)
  d<-read.delim(text=paste(l[(start+1):(end-1)],collapse="\n"),check.names=FALSE,stringsAsFactors=FALSE)
  stopifnot(nrow(d)==22277,identical(names(d)[-1],sample),!anyDuplicated(d[[1]]))
  x<-as.matrix(d[-1]);rownames(x)<-d[[1]]
  stopifnot(is.numeric(x),all(is.finite(x)),all(x>0),max(x)>100)
  # GEO documents gcRMA, and observed positive linear values support explicit log2.
  # Primary: preserve source normalization; sensitivity: quantile normalize within 36 arrays.
  xlog<-log2(x)
  an<-readLines(gzfile(paths["annotation"]),warn=FALSE)
  ah<-grep("^ID\\t",an);stopifnot(length(ah)==1)
  a<-read.delim(text=paste(an[ah:(match("!platform_table_end",an)-1L)],collapse="\n"),quote="",comment.char="",check.names=FALSE,fill=TRUE,colClasses="character")
  a<-a[,c("ID","Gene symbol","Gene ID")];names(a)<-c("probe","symbol","entrez")
  stopifnot(!anyDuplicated(a$probe),setequal(a$probe,rownames(x)))
  a<-a[match(rownames(x),a$probe),];stopifnot(identical(a$probe,rownames(x)))
  a$symbol<-trimws(a$symbol);a$entrez<-trimws(a$entrez)
  valid<-!is.na(a$entrez)&!is.na(a$symbol)&grepl("^[0-9]+$",a$entrez)&nzchar(a$symbol)&!grepl("///",a$symbol,fixed=TRUE)
  m<-a[valid,]; ids<-split(seq_len(nrow(m)),m$entrez)
  conflicting_symbols<-vapply(ids,function(i)length(unique(m$symbol[i]))!=1,logical(1))
  ids<-ids[!conflicting_symbols]
  symbols<-vapply(ids,function(i)m$symbol[i[1]],"")
  stopifnot(length(ids)>10000)
  write_tsv(data.frame(probes_total=nrow(a),probes_unambiguous=sum(valid),genes_conflicting_symbol=sum(conflicting_symbols),genes_mapped=length(ids)),"annotation_qc.tsv")
  write_tsv(data.frame(entrez=names(ids),symbol=unname(symbols),n_probes=lengths(ids)),"gene_mapping.tsv")
  collapse<-function(z){
    z<-z[valid,,drop=FALSE]
    if(!requireNamespace("matrixStats",quietly=TRUE)) stop("Install matrixStats.")
    z2<-t(vapply(ids,function(i)if(length(i)==1L) unname(z[i,]) else matrixStats::colMedians(z,rows=i),numeric(ncol(z))))
    colnames(z2)<-colnames(z);rownames(z2)<-names(ids)
    z2
  }
  y_all<-collapse(xlog); y<-y_all[,primary$sample,drop=FALSE]
  y_q<-collapse(normalizeBetweenArrays(xlog[,primary$sample,drop=FALSE],method="quantile"))
  y_legacy<-collapse(normalizeBetweenArrays(log2(x+1),method="quantile"))
  stopifnot(identical(colnames(y),primary$sample),identical(colnames(y_q),primary$sample),identical(rownames(y),rownames(y_q)))
  limma_table<-function(mat,md,adjust=TRUE) {
    stopifnot(identical(colnames(mat),md$sample),length(unique(md$group))==2,
      all(is.finite(mat)))
    md$group<-factor(md$group,levels=c("Control","CKD"));md$sex<-factor(md$sex,levels=c("Female","Male"))
    design<-if(adjust)model.matrix(~group+sex,md)else model.matrix(~group,md)
    if(qr(design)$rank!=ncol(design)||nrow(design)<=ncol(design))stop("Non-estimable design")
    fit<-eBayes(lmFit(mat,design))
    t<-topTable(fit,coef="groupCKD",number=Inf,sort.by="P",confint=TRUE)
    t$entrez<-rownames(t);t$symbol<-unname(symbols[t$entrez])
    t$significant<-t$adj.P.Val<=0.05 & abs(t$logFC)>=1
    t[,c("entrez","symbol","logFC","CI.L","CI.R","AveExpr","t","P.Value","adj.P.Val","B","significant")]
  }
  primary_de<-limma_table(y,primary)
  source("R/revision_interaction.R",local=TRUE)
  revision_interaction(y,primary,symbols,out)
  unadjusted<-limma_table(y,primary,FALSE)
  quantile<-limma_table(y_q,primary)
  mixed<-limma_table(y_legacy,meta,FALSE)
  tests<-list(primary=primary_de,unadjusted=unadjusted,quantile=quantile,mixed_compartment_diagnostic=mixed)
  for(n in names(tests)) write_tsv(tests[[n]],paste0("DE_",n,".tsv"))
  sig<-function(t)t$entrez[t$significant]
  summary<-do.call(rbind,lapply(names(tests),function(n){
    t<-tests[[n]];data.frame(model=n,n_genes=nrow(t),DEG=sum(t$significant),up=sum(t$significant & t$logFC>0),down=sum(t$significant & t$logFC<0),overlap_primary=length(intersect(sig(t),sig(primary_de))),logFC_correlation=cor(primary_de$logFC,t$logFC[match(primary_de$entrez,t$entrez)],method="spearman"))
  }))
  write_tsv(summary,"model_comparison.tsv")
  old<-read.delim("results/tables/DE_significant_genes.tsv",check.names=FALSE)
  stopifnot("gene"%in%names(old),"logFC"%in%names(old))
  old_genes<-unique(old$gene)
  # Compare only unique symbols on both sides; mapping and preprocessing differ.
  primary_symbols<-primary_de$symbol[!duplicated(primary_de$symbol)&!duplicated(primary_de$symbol,fromLast=TRUE)]
  old_match<-old[!duplicated(old$gene)&!duplicated(old$gene,fromLast=TRUE)&old$gene%in%primary_symbols,]
  comparison<-merge(old_match[,c("gene","logFC")],primary_de[primary_de$symbol%in%primary_symbols,c("symbol","logFC","adj.P.Val","significant")],by.x="gene",by.y="symbol",suffixes=c("_historical","_primary"))
  write_tsv(comparison,"historical_DEG_comparison.tsv")
  write_tsv(data.frame(historical_DEG=length(old_genes),matched_unique_symbols=nrow(comparison),retained_significance=sum(comparison$significant),same_direction_retained=sum(comparison$significant & sign(comparison$logFC_historical)==sign(comparison$logFC_primary))),"historical_summary.tsv")
  qc<-function(mat,md,file,by_compartment=FALSE){
    vv<-apply(mat,1,var);selected<-names(sort(vv[vv>0],decreasing=TRUE))[seq_len(min(2000,sum(vv>0)))]
    pc<-prcomp(t(mat[selected,,drop=FALSE]),center=TRUE,scale.=FALSE)
    pct<-100*pc$sdev^2/sum(pc$sdev^2)
    write_tsv(data.frame(component=seq_along(pct),variance_pct=pct),sub("\\.png$","_variance.tsv",file))
    cl<-if(by_compartment)paste(md$compartment,md$group,sep=" / ")else md$group
    palette<-setNames(c("#087E8B","#D44E35","#7C879D")[seq_along(unique(cl))],unique(cl))
    png(file.path(out,file),width=1500,height=1050,res=150)
    plot(pc$x[,1:2],col=palette[cl],pch=ifelse(md$sex=="Female",16,17),xlab=sprintf("PC1 (%.1f%%)",pct[1]),ylab=sprintf("PC2 (%.1f%%)",pct[2]),main=if(by_compartment)"Exploratory PCA: all arrays"else "Primary cohort: tubulointerstitial PCA")
    legend("topright",legend=names(palette),col=palette,pch=16,bty="n",cex=.8)
    legend("bottomright",legend=c("Female","Male"),pch=c(16,17),bty="n",cex=.8)
    dev.off()
    write_tsv(data.frame(md,PC1=pc$x[,1],PC2=pc$x[,2]),sub("\\.png$",".tsv",file))
  }
  qc(y_all,meta,"PCA_all_arrays.png",TRUE);qc(y,primary,"PCA_primary.png")
  png(file.path(out,"volcano_primary.png"),width=1500,height=1050,res=150)
  with(primary_de,{
    plot(logFC,-log10(pmax(adj.P.Val,.Machine$double.xmin)),pch=16,cex=.45,col=ifelse(significant,ifelse(logFC>0,"#D44E35","#087E8B"),"#B9BEC5"),xlab="log2 fold change: CKD vs control",ylab="-log10(BH FDR)",main="Primary model: compartment restricted + sex")
    abline(h=-log10(.05),v=c(-1,1),lty=2,col="gray40")
  })
  dev.off()
  capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
  print(summary); print(read.delim(file.path(out,"historical_summary.tsv")))
  cat("REVISION_DE_COMPLETE\n")
}
main()
