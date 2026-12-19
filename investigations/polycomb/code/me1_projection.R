# investigations/polycomb/code/me1_projection.R
# Reconstruct the H3K27me1 PCA comparison with R prcomp on the reported autosomal regions.
options(warn=1)
dir0 <- file.path(Sys.getenv("PC"),"results")
tab <- function(f) read.delim(file.path(dir0,f),check.names=FALSE)
z <- tab("coding_me1_counts.tsv.gz")
s <- tab("coding_me1_libraries.tsv")
archive <- tab("coding_references.tsv.gz")
archive <- archive[as.logical(archive$reported),]
order0 <- tab("figure_pca_points.tsv")
order0 <- order0[order0$archive=="v2",]
stopifnot(nrow(order0)==8,all(grepl("18.039216",order0$color[1:4],fixed=TRUE)))
target <- order0[c(5:8,1:4),c("x","y")]
check <- tab("me1_pca_samples.tsv")
result <- list()
i <- 0L
for (mark in c("map30","unique","all")){
  data0 <- z[z$scope=="ref_raw"&z$mode==mark,]
  rownames(data0) <- data0$id
  y <- as.matrix(data0[archive$id,s$key])
  stopifnot(nrow(y)==19633,all(is.finite(y)),identical(rownames(y),archive$id))
  for(source in c("all","significant","other")){
    q <- switch(source,all=rep(TRUE,nrow(y)),significant=archive$FDR<=.05,other=archive$FDR>.05)
    selected <- y[q,]
    if (source=="significant") stopifnot(nrow(selected)==780)
    for(scale in c("none","depth")){
      normalized <- selected
      if(scale=="depth"){
        relative <- s[[mark]]/exp(mean(log(s[[mark]])))
        normalized <- sweep(selected,2,relative,"/")
      }
      normalized[normalized<=1] <- 1
      pc <- prcomp(t(log2(normalized)))
      v <- pc$sdev^2/sum(pc$sdev^2)
      a <- abs(cor(pc$x[,1:2],as.integer(s$condition=="mut")))
      b <- abs(cor(pc$x[,1:2],as.integer(s$age=="P78")))
      for(j in 1:2){
        if(mark=="map30"&&scale=="depth"&&source!="other"){
          label <- if(source=="all") "all" else "archive"
          prev <- check[check$scope=="ref_raw" & check$normalization=="depth" & check$selection==label & check$transform=="log2",]
          stopifnot(identical(prev$key,s$key))
          w <- prev[[paste0("pc",j)]]
          stopifnot(max(abs(w-pc$x[,j]*sign(cor(w,pc$x[,j]))))<1e-7)
        }
        i<-i+1L
        result[[i]] <- data.frame(mark=mark,normalization=scale,scope=source,n=sum(q),pc=j,
                   fraction=v[j],genotype_abs=a[j],collection_abs=b[j],
                   archived_abs=abs(cor(pc$x[,j],target[,j])))
      }
    }
  }
}
a <- do.call(rbind,result)
print(a)
write.table(a,file.path(dir0,"me1_projection_R.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(sessionInfo())
