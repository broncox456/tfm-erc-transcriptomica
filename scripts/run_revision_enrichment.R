# Directional over-representation analysis with the actual tested, mapped universe.
# Rscript --vanilla scripts/run_revision_enrichment.R results_revision_v2 revision-cache
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
out<-args[1];cache<-args[2]
d<-read.delim(file.path(out,"DE_primary.tsv"),colClasses=c(entrez="character"),check.names=FALSE)
stopifnot(!anyDuplicated(d$entrez),all(is.finite(d$logFC)),all(is.finite(d$adj.P.Val)))
u<-d$entrez
sets<-list(up=d$entrez[d$significant & d$logFC>0],down=d$entrez[d$significant & d$logFC<0])
suppressPackageStartupMessages({library(AnnotationDbi);library(org.Hs.eg.db);library(GO.db);library(digest)})
go<-AnnotationDbi::select(org.Hs.eg.db,keys=intersect(u,keys(org.Hs.eg.db,keytype="ENTREZID")),columns=c("GOALL","ONTOLOGYALL"),keytype="ENTREZID")
go<-unique(go[!is.na(go$GOALL)&!is.na(go$ONTOLOGYALL),c("ENTREZID","GOALL","ONTOLOGYALL")])
stopifnot(nrow(go)>0)
write_tsv<-function(d,name)write.table(d,file.path(out,name),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
ora<-function(map, pathway, universe, hit, title, family, direction){
  # The universe is the subset of all tested genes annotated in this family.
  map<-unique(map[map$gene%in%universe,])
  annotated<-unique(map$gene)
  selected<-intersect(hit,annotated)
  N<-length(annotated); n<-length(selected)
  groups<-split(map$gene,map$term)
  groups<-groups[lengths(groups)>=10 & lengths(groups)<=500]
  if(!length(groups))stop("No eligible terms: ",family)
  rows<-lapply(names(groups),function(term){
    ids<-groups[[term]]; overlap<-intersect(ids,selected)
    k<-length(overlap); M<-length(ids)
    data.frame(family=family,direction=direction,term=term,description=unname(title[term]),overlap=k,term_size=M,selected_annotated=n,universe_annotated=N,p=if(n==0)1 else phyper(k-1,M,N-M,n,lower.tail=FALSE),genes=paste(overlap,collapse=";"))
  })
  r<-do.call(rbind,rows);r$FDR<-p.adjust(r$p,method="BH")
  r[order(r$FDR,r$p),]
}
go_terms<-unique(go$GOALL)
go_titles<-AnnotationDbi::mapIds(GO.db,keys=go_terms,column="TERM",keytype="GOID",multiVals="first")
results<-list()
for(ont in c("BP","MF","CC")){
  g<-go[go$ONTOLOGYALL==ont,]
  map<-data.frame(gene=g$ENTREZID,term=g$GOALL)
  for(direction in names(sets)){
    results[[paste0("GO_",ont,"_",direction)]]<-ora(map,NULL,u,sets[[direction]],go_titles,paste0("GO_",ont),direction)
  }
}
# KEGG retrieval is deliberately explicit and errors are not silently converted to no results.
url<-c("https://rest.kegg.jp/link/pathway/hsa","https://rest.kegg.jp/list/pathway/hsa")
files<-file.path(cache,c("kegg_hsa_link.tsv","kegg_hsa_pathways.tsv"))
options(timeout=90)
for(i in seq_along(files))if(!file.exists(files[i])){
  tmp<-paste0(files[i],".part");download.file(url[i],tmp,mode="wb")
  if(!file.rename(tmp,files[i]))stop("Unable to save KEGG source")
}
hashes<-vapply(files,function(p)digest(file=p,algo="sha256"),"")
k<-read.delim(files[1],header=FALSE,quote="",colClasses="character")
titles<-read.delim(files[2],header=FALSE,quote="",colClasses="character")
stopifnot(ncol(k)==2,ncol(titles)==2,all(grepl("^hsa:",k$V1)),all(grepl("^path:hsa",k$V2)))
kmap<-data.frame(gene=sub("^hsa:","",k$V1),term=sub("^path:","",k$V2))
ktitles<-setNames(titles$V2,sub("^path:","",titles$V1))
stopifnot(all(kmap$term%in%names(ktitles)))
for(direction in names(sets))results[[paste0("KEGG_",direction)]]<-ora(kmap,NULL,u,sets[[direction]],ktitles,"KEGG",direction)
all_results<-do.call(rbind,results);all_results$FDR_global<-p.adjust(all_results$p,method="BH")
write_tsv(all_results[order(all_results$FDR_global,all_results$p),],"enrichment_all.tsv")
write_tsv(all_results[all_results$FDR<=0.05,],"enrichment_directional_FDR05.tsv")
write_tsv(data.frame(database=c("org.Hs.eg.db","GO.db","KEGG_link","KEGG_titles"),version_or_sha256=c(as.character(packageVersion("org.Hs.eg.db")),as.character(packageVersion("GO.db")),unname(hashes)),source=c("Bioconductor","Bioconductor",url),retrieved_or_run_date=as.character(Sys.Date())),"enrichment_sources.tsv")
sumtab<-do.call(rbind,lapply(names(results),function(n){r<-results[[n]];data.frame(test=n,terms=nrow(r),selected_annotated=r$selected_annotated[1],universe_annotated=r$universe_annotated[1],FDR05=sum(r$FDR<=0.05))}))
write_tsv(sumtab,"enrichment_summary.tsv")
capture.output(sessionInfo(),file=file.path(out,"enrichment_sessionInfo.txt"))
print(sumtab)
cat("REVISION_ENRICHMENT_COMPLETE\n")
