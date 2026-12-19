# investigations/polycomb/code/pair_verify.R
# Reconstruct each H3K36me2 selection, methyl-mark change and read fraction from tabular inputs.
options(warn=1)
root <- file.path(Sys.getenv("PC"),"results")
arg <- commandArgs(trailingOnly=TRUE)
stopifnot(length(arg)==1L,arg %in% c("initial","all"))
readtab <- function(path) read.delim(file.path(root,path),check.names=FALSE)
study <- function(name) readtab(paste0("pair_shares_",arg,"_",name))
err <- function(x,y,limit=1e-8){
  stopifnot(length(x)==length(y), all(is.finite(x)),all(is.finite(y)))
  gap <- max(abs(x-y))
  if(gap>limit)stop(sprintf("Maximum difference %.12g over %d values",gap,length(x)))
  gap
}
k <- readtab("me1_blocks_positions.tsv.gz")
source <- readtab("tri_positions_blocks.tsv.gz")
g <- study("genes.tsv.gz")
n <- study("positions.tsv.gz")
info <- study("support.tsv.gz")
reported <- study("effects.tsv")
samp <- study("library.tsv.gz")
constrained <- study("constraints.tsv.gz")
stopifnot(nrow(n)==1451*36,nrow(g)==1451L,!anyDuplicated(g$id),
  identical(k$block,source$block),identical(k$id,source$id))
high <- match(n$high,k$block)
low <- match(n$low,k$block)
stopifnot(identical(k$id[high],n$gene),identical(k$id[low],n$gene),all(n$gene %in% g$id))
use <- as.logical(k$expressed)&as.logical(k$internal)&k$id%in%g$id
stopifnot(sum(use)==11509)
byp <- split(which(use),k$id[use])
meta <- readtab("k36_metadata.tsv")
signal <- list()
for(tag in c("H3K36me2","H3K36me3")){
  t <- meta[meta$mark==tag,]
  t <- t[order(t$condition,t$rep),]
  stopifnot(all(t$rep==1:6),all(t$condition==rep(c("ctrl","mut"),each=6)))
  v <- log2(1+as.matrix(source[,t$track]))
  if(tag=="H3K36me2")err(v,log2(1+as.matrix(k[,t$track])))
  signal[[tag]] <- v[,7:12]-v[,1:6]
}
index <- function(s) as.integer(strsplit(s,",",fixed=TRUE)[[1]])
checked <- list()
for(t in 0:35) {
  rows <- which(n$split==t)
  x <- info[info$setting=="sequence_none_raw"&info$split==t,]
  stopifnot(nrow(x)==1,length(rows)==1451,!anyDuplicated(n$gene[rows]))
  a <- index(x$selected)
  b <- index(x$control)
  checked_index <- index(x$checked)
  stopifnot(identical(sort(c(a,b,checked_index)),1:6))
  v <- rowMeans(signal$H3K36me2[,a])
  up <- vapply(byp,function(ix) ix[which.max(round(v[ix],10))],integer(1))
  down <- vapply(byp,function(ix) ix[which.min(round(v[ix],10))],integer(1))
  stopifnot(all(high[rows]==up[n$gene[rows]]),all(low[rows]==down[n$gene[rows]]))
  z <- lapply(signal,function(values) {
    delta <- rowMeans(values[,checked_index])
    delta[high[rows]]-delta[low[rows]]
  })
  m <- n$sequence_none_raw[rows]
  e <- err(z$H3K36me2,n$validated[rows])
  checked[[t+1]] <- data.frame(split=t,n=length(rows),maximum_error=e,
            H3K36me2=sum(m*z$H3K36me2),H3K36me3=sum(m*z$H3K36me3))
}
held <- do.call(rbind,checked)
previous <- readtab(paste0("tri_within_",arg,"_validation.tsv"))
for(mark in c("k36me2","k36me3")) {
  z <- subset(previous,rule=="sequence"&adjust=="none"&subset=="all"&marker==mark)
  err(z$estimate,mean(held[[paste0("H3K",substring(mark,2))]]))
}
cat("Independent selections and mean held differences",nrow(n),
    mean(held$H3K36me2),mean(held$H3K36me3),"\n")
result <- list()
for(assay in c("early","adult","ac","me1",if(arg=="all")c("normal","ub") else NULL)){
  counts <- subset(readtab(paste0("me1_blocks_",assay,"_counts.tsv.gz")),mode=="map30")
  meta <- readtab(paste0("coding_",assay,"_libraries.tsv"))
  stopifnot(identical(counts$block,k$block),identical(counts$bp,k$bp))
  rates <- as.matrix(counts[,meta$key])/counts$bp
  x <- rates[high,]; y <- rates[low,]
  ok <- (x+y)>0
  shares <- x/(x+y)
  shares[!ok] <- .5
  shares <- 100*shares
  for(setting0 in unique(info$setting)){
    w <- n[[setting0]]/36
    err(sum(w),1.)
    score <- colSums(w*shares)
    restricted <- constrained[constrained$setting==setting0&constrained$marker==assay,]
    if(nrow(restricted)){
      ix <- match(restricted$key,meta$key)
      err(score[ix],rep(50,length(ix)))
      err(score[ix],restricted$average)
    }
    observed <- subset(samp,setting==setting0 & zero=="half" & outcome==assay)
    if(!nrow(observed)) next
    ids <- match(observed$sample,meta$key)
    e <- err(score[ids],observed$share)
    d <- meta[ids,]
    d$level <- score[ids]
    d$group <- as.integer(d$condition!=d$condition[1])
    # Construct a full-rank model directly. Within a genotype the sex
    # contrast is used only if it can be identified apart from date.
    terms <- "group"
    if(length(unique(d$collection))>1L)terms<-c("collection",terms)
    if(length(unique(d$sex))>1L){
      tmp <- model.matrix(reformulate(c(terms,"sex")),d)
      if(qr(tmp)$rank==ncol(tmp))terms<-c(terms,"sex")
    }
    fit <- lm(reformulate(terms,response="level"),d)
    point <- unname(coef(fit)["group"])
    interval <- unname(confint(fit,"group"))
    mask <- subset(reported,setting==setting0&zero=="half"&comparison=="position"&outcome==assay)
    stopifnot(nrow(mask)==1)
    e1 <- err(point,mask$estimate)
    e2 <- err(as.numeric(interval),c(mask$low,mask$high))
    result[[length(result)+1]] <- data.frame(marker=assay,setting=setting0,n=nrow(d),estimate=point,
                          maximum_error=max(e,e1,e2),df=df.residual(fit))
    if(setting0=="sequence_none_raw"&&assay%in%c("early","adult","ac","me1")){
      # Weighted high-versus-low preferences within each individual gene.
      norm <- rowsum(w,n$gene)
      gmeans <- rowsum(w*shares,n$gene)/as.vector(norm)
      delta <- rowMeans(gmeans[,d$group==1,drop=FALSE])-rowMeans(gmeans[,d$group==0,drop=FALSE])
      err(delta[g$id],g[[assay]])
      err(norm[g$id,1],g$weight)
    }
  }
}
out <- do.call(rbind,result)
stopifnot(nrow(out)==nrow(subset(reported,zero=="half"&comparison=="position"&outcome!="adult_minus_early")))
cat("Independent fraction and interval checks",nrow(out),"maximum error",max(out$maximum_error),"\n")
for(entry in c("held","out")){
  write.table(get(entry),file.path(root,paste0("pair_verify_",arg,"_",entry,".tsv")),
              sep="\t",quote=FALSE,row.names=FALSE)
}
print(sessionInfo())
