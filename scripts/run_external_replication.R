# External replication of the frozen 51-gene discovery signature.
# Run from repository root: Rscript --vanilla scripts/run_external_replication.R revision-cache results_revision_external
main<-function(){
 a<-commandArgs(trailingOnly=TRUE);stopifnot(length(a)==2)
 cache<-a[1];out<-a[2]
 if(dir.exists(out)&&length(list.files(out,all.files=TRUE,no..=TRUE)))stop("Choose a new output directory")
 dir.create(cache,recursive=TRUE,showWarnings=FALSE);dir.create(out,recursive=TRUE,showWarnings=FALSE)
 suppressPackageStartupMessages(library(limma))
 stopifnot(requireNamespace("digest",quietly=TRUE))
 write_tsv<-function(x,n)write.table(x,file.path(out,n),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
 plats<-c("GPL22945","GPL24120")
 urls<-setNames(paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE104nnn/GSE104954/matrix/GSE104954-",plats,"_series_matrix.txt.gz"),plats)
 expected<-c(GPL22945="e75273abc4de3daddbd46890e6bcc573aa8cadb461d6044e95178f8acedabfb8",
             GPL24120="8d971e942afdbd28ba7dcea0824fe876fe4f7c4a85ca5e2b2f3f555431b98c87")
 paths<-file.path(cache,basename(urls));names(paths)<-plats
 options(timeout=180)
 for(i in seq_along(paths))if(!file.exists(paths[i])){
   tmp<-paste0(paths[i],".part");download.file(urls[i],tmp,mode="wb")
   if(!file.rename(tmp,paths[i]))stop("Unable to save source")
 }
 hash<-vapply(paths,function(p)digest::digest(file=p,algo="sha256"),"")
 stopifnot(identical(unname(hash),unname(expected)))
 discovery_path<-"docs/revision_evidence/DE_significant_primary.tsv"
 dh<-digest::digest(file=discovery_path,algo="sha256")
 # Windows and Unix checkouts may differ in EOL; freeze normalized LF bytes for portable reproduction.
 disc_lines<-readLines(discovery_path,warn=FALSE)
 normalized<-paste0(paste(disc_lines,collapse="\n"),"\n")
 dh_norm<-digest::digest(normalized,algo="sha256",serialize=FALSE)
 expected_dh<-"859b3f01d3a82c08c45cdb17416da528ff2ed6722b3177820c633ebf8feb2155"
 if(dh!=expected_dh && dh_norm!=expected_dh)stop("Frozen discovery gene table differs from validated release")
 disc<-read.delim(discovery_path,colClasses=c(entrez="character"),check.names=FALSE)
 stopifnot(nrow(disc)==51,!anyDuplicated(disc$entrez),all(disc$significant),sum(disc$logFC>0)==35,sum(disc$logFC<0)==16)
 write_tsv(data.frame(source=c(plats,"frozen_signature"),url=c(unname(urls),"https://github.com/broncox456/tfm-erc-transcriptomica/blob/0f97258fe708f0b17976cc5e34c6611f0b34be8e/docs/revision_evidence/DE_significant_primary.tsv"),sha256=c(unname(hash),dh)),"external_source_manifest.tsv")
 read_geo<-function(path,plat){
  l<-readLines(gzfile(path),warn=FALSE)
  field<-function(key,n=1){
   rows<-grep(paste0("^",key,"\\t"),l,value=TRUE)
   stopifnot(length(rows)>=n)
   gsub('^"|"$',"",strsplit(rows[n],"\t",fixed=TRUE)[[1]][-1])
  }
  sam<-field("!Sample_geo_accession");title<-field("!Sample_title")
  tissue<-field("!Sample_characteristics_ch1",1);dx<-field("!Sample_characteristics_ch1",2)
  platform<-field("!Sample_platform_id");proc<-field("!Sample_data_processing")
  stopifnot(all(tissue=="tissue: Tubulointerstitium from kidney biopsy"),all(platform==plat),
            length(unique(proc))==1,grepl("RMA",proc[1]),grepl("Combat",proc[1]),length(sam)==length(dx),
            all(grepl("^H[0-9]+-Tub-[A-Za-z&]+[0-9]+$",title)),!anyDuplicated(sam),!anyDuplicated(title))
  batch<-sub("^(H[0-9]+)-Tub-.*$","\\1",title)
  code<-sub("^H[0-9]+-Tub-([A-Za-z&]+)[0-9]+$","\\1",title)
  id<-sub("^H[0-9]+-Tub-[A-Za-z&]+([0-9]+)$","\\1",title)
  stopifnot(all((code=="LD")==(!nzchar(dx))),all((code=="TN")== (dx=="diagnosis: Tumor nephrectomy")))
  group<-ifelse(code=="LD","Control",ifelse(code=="TN","Exclude","Disease"))
  md<-data.frame(sample=sam,title,batch,code,id,diagnosis=dx,platform,group,stringsAsFactors=FALSE)
  begin<-match("!series_matrix_table_begin",l);end<-match("!series_matrix_table_end",l)
  stopifnot(!is.na(begin),!is.na(end),begin<end)
  d<-read.delim(text=paste(l[(begin+1):(end-1)],collapse="\n"),check.names=FALSE)
  stopifnot(all(grepl("^[0-9]+_at$",d[[1]])),!anyDuplicated(d[[1]]),identical(names(d)[-1],sam))
  mat<-as.matrix(d[-1]);rownames(mat)<-sub("_at$","",d[[1]])
  stopifnot(all(is.finite(mat)),nrow(mat)==12074,is.numeric(mat),min(mat)>0,max(mat)<30)
  list(meta=md,expr=mat)
 }
 z<-Map(read_geo,paths,plats)
 stopifnot(setequal(rownames(z[[1]]$expr),rownames(z[[2]]$expr)))
 allmat<-cbind(z[[1]]$expr,z[[2]]$expr[rownames(z[[1]]$expr),,drop=FALSE])
 meta<-rbind(z[[1]]$meta,z[[2]]$meta)
 stopifnot(nrow(meta)==195,!anyDuplicated(meta$sample),!anyDuplicated(meta$title),identical(meta$sample,colnames(allmat)))
 meta$included_primary<-meta$batch%in%c("H5","H7") & meta$group!="Exclude"
 meta$reason<-ifelse(meta$group=="Exclude","Tumor nephrectomy",ifelse(!meta$included_primary,"No living donor control in batch",""))
 md<-meta[meta$included_primary,];mat<-allmat[,md$sample,drop=FALSE]
 stopifnot(nrow(md)==120,sum(md$group=="Control")==21,sum(md$group=="Disease")==99,
            !anyDuplicated(paste(md$batch,md$id)),!anyDuplicated(md$id))
 write_tsv(meta,"external_cohort_audit.tsv")
 write_tsv(as.data.frame(with(meta,table(batch,group,included_primary))),"external_cohort_counts.tsv")
 write_tsv(as.data.frame(with(md,table(batch,group))),"external_primary_counts.tsv")
 write_tsv(as.data.frame(with(md,table(batch,diagnosis))),"external_primary_diagnoses.tsv")
 matched<-intersect(disc$entrez,rownames(mat))
 frozen<-disc[match(matched,disc$entrez),]
 stopifnot(identical(frozen$entrez,matched),length(matched)>=30)
 unmapped<-disc[!disc$entrez%in%matched,c("entrez","symbol","logFC")]
 write_tsv(unmapped,"external_unmapped_discovery.tsv")
 fit_one<-function(m,md,name){
  stopifnot(identical(colnames(m),md$sample),all(is.finite(m)))
  md$group<-factor(md$group,levels=c("Control","Disease"));md$batch<-factor(md$batch)
  design<-if(nlevels(md$batch)>1)model.matrix(~group+batch,md)else model.matrix(~group,md)
  stopifnot(qr(design)$rank==ncol(design),all(table(md$group)>1))
  fit<-eBayes(lmFit(m,design))
  tt<-topTable(fit,coef="groupDisease",number=Inf,sort.by="none",confint=TRUE)
  i<-match(matched,rownames(tt));stopifnot(!anyNA(i))
  tt<-tt[i,]
  d<-data.frame(entrez=matched,symbol=frozen$symbol,discovery_logFC=frozen$logFC,
                discovery_FDR=frozen$adj.P.Val,external_logFC=tt$logFC,external_CI.L=tt$CI.L,
                external_CI.R=tt$CI.R,external_p=tt$P.Value,external_genomewide_FDR=tt$adj.P.Val)
  d$external_targeted_FDR<-p.adjust(d$external_p,"BH")
  d$same_direction<-sign(d$discovery_logFC)==sign(d$external_logFC)
  d$replicated<-d$same_direction & d$external_targeted_FDR<=.05
  d$replicated_abs1<-d$replicated & abs(d$external_logFC)>=1
  d<-d[order(d$external_targeted_FDR,d$external_p),]
  write_tsv(d,paste0("external_gene_results_",name,".tsv"))
  data.frame(model=name,controls=sum(md$group=="Control"),disease=sum(md$group=="Disease"),
             frozen_genes=nrow(disc),mapped_genes=nrow(d),same_direction=sum(d$same_direction),
             replicated=sum(d$replicated),replicated_abs1=sum(d$replicated_abs1),
             same_direction_genomewide_FDR05=sum(d$same_direction & d$external_genomewide_FDR<=.05),
             logFC_spearman=cor(d$discovery_logFC,d$external_logFC,method="spearman"))
 }
 strict_dx<-paste0("diagnosis: ",c("Diabetic nephropathy","Focal segmental glomerulosclerosis",
                  "Membranous glomerulonephropathy","Hypertensive nephropathy","IgA nephropathy"))
 subsets<-list(primary=rep(TRUE,nrow(md)),H5=md$batch=="H5",H7=md$batch=="H7",
               chronic_nephropathy_subset=md$group=="Control"|md$diagnosis%in%strict_dx)
 model_summary<-do.call(rbind,lapply(names(subsets),function(n){s<-subsets[[n]];fit_one(mat[,s,drop=FALSE],md[s,],n)}))
 write_tsv(model_summary,"external_replication_summary.tsv")
 # Equal-weight direction-signed signature, no training or diagnostic thresholds in this cohort.
 gene_mat<-mat[matched,,drop=FALSE];sdv<-apply(gene_mat,1,sd)
 stopifnot(all(sdv>0),all(is.finite(sdv)))
 standardized<-t(scale(t(gene_mat)))
 score<-colMeans(standardized*sign(frozen$logFC))
 stopifnot(identical(names(score),md$sample))
 scoremd<-data.frame(md,score=unname(score))
 scoremd$group<-factor(scoremd$group,levels=c("Control","Disease"))
 scorefit<-lm(score~group+batch,data=scoremd)
 design<-model.matrix(scorefit);bread<-solve(crossprod(design))
 # HC3 covariance; two-sided t approximation with residual degrees of freedom.
 resid<-residuals(scorefit);weights<-(resid/(1-hatvalues(scorefit)))^2
 vcov_hc3<-bread %*% crossprod(design,design*weights) %*% bread
 ix<-match("groupDisease",names(coef(scorefit)))
 beta<-coef(scorefit)[ix];se<-sqrt(vcov_hc3[ix,ix]);df<-df.residual(scorefit)
 score_summary<-data.frame(controls=sum(scoremd$group=="Control"),disease=sum(scoremd$group=="Disease"),
                          effect=unname(beta),HC3_SE=se,CI.L=unname(beta-qt(.975,df)*se),
                          CI.R=unname(beta+qt(.975,df)*se),p=2*pt(-abs(beta/se),df),
                          conventional_p=coef(summary(scorefit))[ix,4])
 # Conventional model p-value is included for sensitivity; HC3 is the primary score inference.
 write_tsv(score_summary,"external_score_summary.tsv")
 write_tsv(scoremd[,c("sample","batch","group","score")],"external_score.tsv")
 png(file.path(out,"external_signature_score.png"),width=1600,height=1050,res=160)
 par(mar=c(5,5,3,1),las=1)
 groups<-factor(paste(scoremd$batch,scoremd$group,sep=" / "),levels=c("H5 / Control","H5 / Disease","H7 / Control","H7 / Disease"))
 labels<-paste0(levels(groups)," (n=",as.integer(table(groups)),")")
 bp<-boxplot(score~groups,data=scoremd,col=c("#B2DFDF","#F2B49D","#B2DFDF","#F2B49D"),outline=FALSE,names=labels,
             ylab="Signed standardized expression score",xlab="",main=sprintf("External cohort: %d of %d frozen genes",length(matched),nrow(disc)))
 set.seed(123);
 stripchart(score~groups,data=scoremd,vertical=TRUE,method="jitter",jitter=.14,add=TRUE,pch=16,col="#36454F",cex=.65)
 abline(h=0,lty=2,col="#828282");dev.off()
 primary<-read.delim(file.path(out,"external_gene_results_primary.tsv"))
 png(file.path(out,"external_effect_concordance.png"),width=1300,height=1150,res=160)
 par(mar=c(5,5,3,1),las=1)
 cols<-ifelse(primary$replicated,"#087E8B",ifelse(primary$same_direction,"#A6B2BE","#D44E35"))
 plot(primary$discovery_logFC,primary$external_logFC,pch=19,col=cols,xlab="Discovery log2 fold change",ylab="External log2 fold change",main="External replication of fixed discovery genes")
 abline(h=0,v=0,lty=2,col="gray60")
 legend("topleft",legend=c("Same direction & targeted FDR <= .05","Same direction only","Opposite direction"),col=c("#087E8B","#A6B2BE","#D44E35"),pch=19,bty="n",cex=.8)
 dev.off()
 capture.output(sessionInfo(),file=file.path(out,"external_sessionInfo.txt"))
 print(model_summary);print(score_summary);cat("EXTERNAL_REPLICATION_COMPLETE\n")
}
main()
