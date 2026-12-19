# investigations/polycomb/code/normal_figure.R
# Verify Fig. 8C associations over all recorded rows, with no gene mapping required.
# Enrichment and RNA abundance retain their published, separate measurement units.
root <- file.path(Sys.getenv("PC"),"results")
rd <- function(f)read.delim(file.path(root,f),check.names=FALSE,stringsAsFactors=FALSE)
save_tab <- function(d,label)write.table(d,file.path(root,paste0("parmar_",label,".tsv")),
                             sep="\t",quote=FALSE,row.names=FALSE)
source8 <- rd("parmar_8C.tsv.gz")
source9 <- rd("parmar_9C.tsv.gz")
stopifnot(nrow(source8)==15419L,nrow(source9)==20994L,!anyNA(source8[,-1]),
          all(as.matrix(source8[,-1])>=0),sum(source9$late>2*source9$early)==526L)
pairs <- rd("parmar_remeasured.tsv.gz")
expected <- subset(rd("parmar_agreement.tsv"),pop=="overall" & first=="published" & second=="published_rna")
stopifnot(nrow(pairs)==11992L,nrow(expected)==1L,!anyDuplicated(pairs$name))
use <- source8[match(pairs$name,source8$name),]
# Allow only sub-picounit round-trip error in the separately saved gene table.
errors <- abs(as.matrix(use[,-1])-as.matrix(pairs[,names(use)[-1]]))
stopifnot(identical(use$name,pairs$name),all(is.finite(errors)),max(errors)<1e-12)
cat("Maximum corresponding numeric error",max(errors),"\n")
me1 <- rowMeans(source8[,c('me1_1','me1_2')])
rna <- rowMeans(source8[,c('rna1','rna2')])
keep <- list(all=rep(TRUE,nrow(source8)),named=source8$name%in%pairs$name,
          positive=rna>0,above_1=rna>1,above_10=rna>10,
          upper_positive=rna>median(rna[rna>0]),lower_positive=rna>0&rna<=median(rna[rna>0]))
measure <- function(x,y){
  stopifnot(sd(x)>0,sd(y)>0)
  c(pearson=cor(x,y),spearman=cor(x,y,method="spearman"),
   log_pearson=cor(log1p(x),log1p(y)))
}
rows <- list()
for(k in names(keep)) {
  for(a in c("me1_1","me1_2","mean"))for(b in c("rna1","rna2","mean")){
    x <- if(a=="mean")me1 else source8[[a]]
    y <- if(b=="mean")rna else source8[[b]]
    v <- keep[[k]]
    summary <- measure(x[v],y[v])
    if(k=="named" && a=="mean" && b=="mean")stopifnot(abs(summary["pearson"]-expected$pearson)<1e-10,
        abs(summary["spearman"]-expected$rho)<1e-10)
    rows[[length(rows)+1L]] <- data.frame(group=k,H3K27me1=a,RNA=b,n=sum(v),n_zero=sum(y[v]==0),
             as.list(summary))
  }
}
data <- do.call(rbind,rows)
# Separate exact zeros before computing deciles to avoid arbitrary ordering of ties.
ids <- integer(length(rna))
ids[rna>0] <- ceiling(10*rank(rna[rna>0],ties.method="average")/sum(rna>0))
stopifnot(all(ids%in%0:10),all((ids==0)==(rna==0)))
df <- do.call(rbind,lapply(0:10,function(j){
  v <- ids==j
  z <- me1[v]
  q <- rna[v]
  data.frame(group=j,n=sum(v),rna_min=min(q),rna_median=median(q),rna_max=max(q),
        me1_median=median(z),me1_p25=quantile(z,.25,names=FALSE),me1_p75=quantile(z,.75,names=FALSE),
        me1_mean=mean(z))
}))
stopifnot(sum(df$n)==nrow(source8))
save_tab(data,'figure8_correlations')
save_tab(df,'figure8_bins')
print(subset(data,H3K27me1=="mean"&RNA=="mean"),row.names=FALSE)
print(df,row.names=FALSE)
print(sessionInfo())

