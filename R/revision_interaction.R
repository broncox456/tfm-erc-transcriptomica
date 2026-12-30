# Follow-up: test disease-by-sex interaction in the frozen discovery cohort.
revision_interaction <- function(y, md, symbols, out) {
  stopifnot(identical(colnames(y),md$sample),!anyDuplicated(md$subject),
            nrow(md)==36,nrow(y)==12502)
  cells <- factor(paste(md$group,md$sex,sep="_"),
                  levels=c("Control_Female","CKD_Female","Control_Male","CKD_Male"))
  stopifnot(identical(as.integer(table(cells)),c(6L,14L,7L,9L)))
  design <- model.matrix(~0+cells)
  colnames(design)<-levels(cells)
  stopifnot(qr(design)$rank==4)
  cm <- cbind(female=c(-1,1,0,0),male=c(0,0,-1,1),interaction=c(1,-1,-1,1))
  rownames(cm)<-colnames(design)
  fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(y,design),cm))
  extract <- function(coef){
    d<-limma::topTable(fit,coef=coef,number=Inf,sort.by="none",confint=TRUE)
    data.frame(entrez=rownames(d),symbol=unname(symbols[rownames(d)]),
               logFC=d$logFC,CI.L=d$CI.L,CI.R=d$CI.R,P.Value=d$P.Value,
               adj.P.Val=d$adj.P.Val,stringsAsFactors=FALSE)
  }
  f<-extract("female");m<-extract("male");i<-extract("interaction")
  stopifnot(identical(f$entrez,m$entrez),identical(f$entrez,i$entrez),
            max(abs((m$logFC-f$logFC)-i$logFC))<1e-8)
  res<-data.frame(entrez=i$entrez,symbol=i$symbol,
    female_logFC=f$logFC,female_CI.L=f$CI.L,female_CI.R=f$CI.R,female_p=f$P.Value,female_FDR=f$adj.P.Val,
    male_logFC=m$logFC,male_CI.L=m$CI.L,male_CI.R=m$CI.R,male_p=m$P.Value,male_FDR=m$adj.P.Val,
    interaction_logFC=i$logFC,interaction_CI.L=i$CI.L,interaction_CI.R=i$CI.R,
    interaction_p=i$P.Value,interaction_FDR=i$adj.P.Val)
  res<-res[order(res$interaction_p),]
  res$interaction_FDR05<-res$interaction_FDR<=.05
  res$interaction_FDR05_abs1<-res$interaction_FDR05 & abs(res$interaction_logFC)>=1
  stopifnot(isTRUE(all.equal(res$interaction_FDR,p.adjust(res$interaction_p,"BH"),tolerance=1e-12)))
  write.table(res,file.path(out,"DE_sex_interaction.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  sumtab<-data.frame(tested=nrow(res),FDR05=sum(res$interaction_FDR05),
                     FDR05_abs1=sum(res$interaction_FDR05_abs1),min_FDR=min(res$interaction_FDR),
                     min_raw_p=min(res$interaction_p),residual_df=fit$df.residual[1])
  write.table(sumtab,file.path(out,"sex_interaction_summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  print(sumtab)
}
