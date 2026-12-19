# investigations/long_genes/check_components.R
# Independent base R reconstruction of the intron and splice comparisons.
options(stringsAsFactors=FALSE)
folder <- file.path(Sys.getenv("RESEARCH"), "investigations")
read_source <- function(filename, dir="long_genes/results") {
  read.delim(file.path(folder,dir,filename), check.names=FALSE, quote="", comment.char="")
}
rna <- function(f) read_source(f,"rna/tables")
pick <- function(x, name, ids) {
  k <- match(ids,x[[name]])
  stopifnot(!anyNA(k), !anyDuplicated(k))
  x[k, ,drop=FALSE]
}
g <- read_source("component_genes.tsv.gz")
p <- g[g$panel=="other" & g$measured_all=="True",,drop=FALSE]
stopifnot(nrow(p)==1219, !anyDuplicated(p$gene_id))
libs <- rna("public_rnaseq_biology.tsv")
libs <- libs[libs$stage=="adult", ]
libs <- libs[order(libs$public_name),]
m <- libs$public_name
stopifnot(all(libs$condition==rep(c("ctrl","mut"),each=7)))
sf <- pick(rna("adult_te_size_factors.tsv"),"sample",m)$size_factor
matrix_for <- function(f) {
  d <- read_source(f)
  a <- rowsum(as.matrix(d[m]),d$gid)
  a[p$gid,]
}
intron <- matrix_for("intron_pairs_sense.tsv.gz")
junc <- read_source("junction_support.tsv.gz")
splice <- rowsum(as.matrix(junc[m]),junc$gene_id)[p$gene_id,]
stopifnot(min(rowMeans(splice))>=10, min(rowMeans(intron))>=10)
iw <- log2(sweep(intron+.5,2,sf,"/"))
jw <- log2(sweep(splice,2,sf,"/")+.5)
pair <- function(a) a[,8:14]-a[,1:7]
stopifnot(max(abs(rowMeans(pair(iw))-p$intron_change))<1e-8,
          max(abs(rowMeans(pair(jw))-p$junction_change))<1e-8)
dna <- pick(read_source("intervals.tsv.gz"),"gid",p$gid)
h <- as.matrix(dna[grep("^evoC-Bap1-(ctrl|mut)-[MF](-B2)?_hmc$",names(dna))])
z <- as.matrix(dna[sub("hmc$","mc",colnames(h))])
stopifnot(ncol(h)==8,all(grepl("ctrl",colnames(h)[1:4])),
          identical(sub("ctrl","mut",colnames(h)[1:4]),colnames(h)[5:8]))
share <- 100*h/(h+z)
target <- share[,5:8]-share[,1:4]
stopifnot(max(abs(rowMeans(target)-p$adult_share_diff))<1e-6)
stat <- read_source("component_effects.tsv.gz")
stat <- subset(stat, specification=="main" & read_cut==10 & outcome=="share")
relative <- read_source("relative_effects.tsv.gz")
relative <- subset(relative, kind=="main" & cut==10 & target=="share" & metric=="intron_minus_junction")
covariates <- c("log_length","density","log_bp","log_junctions","mean_intron","mean_junction",
             "mean_exon","mean_salmon","normal_ex","P7_ex","P14_ex","adult_GC_defined_specificity",
             "d4_signal","d8_signal","d14_signal")
reliable <- function(a) {
  v <- cov(a)
  mean(v[upper.tri(v)])
}
values <- list()
for (which_control in c("none","normal")){
  f <- if(which_control=="none") matrix(1,nrow(p),1) else cbind(1,as.matrix(p[covariates]))
  ok <- complete.cases(f)
  adj <- function(x) lm.fit(f[ok,,drop=FALSE],x[ok,,drop=FALSE])$residuals
  a <- adj(pair(iw))
  b <- adj(pair(jw))
  t <- adj(target)
  for (method in c("rank","pearson","scaled_covariance")){
    calc <- switch(method, rank=function(y)cor(rowMeans(y),rowMeans(t),method="spearman"),
        pearson=function(y)cor(rowMeans(y),rowMeans(t)),
        scaled_covariance=function(y)mean(cov(y,t))/sqrt(reliable(y)*reliable(t)))
    delta <- calc(a)-calc(b)
    ref <- stat$value[stat$control==which_control & stat$method==method & stat$measure=="intron_minus_junction"]
    stopifnot(length(ref)==1, abs(delta-ref)<1e-7)
    values[[length(values)+1]] <- data.frame(model=which_control,n=sum(ok),term=method,value=delta,source=ref)
  }
  x <- rowMeans(t)/sqrt(mean(rowMeans(t)^2))
  ratio <- log2((intron+.5)/(splice+.5))
  slopes <- lm(ratio[ok,] ~ x)$coefficients[2,]
  effect <- lm(slopes ~ relevel(factor(libs$condition),"ctrl")+factor(libs$age_days))
  got <- c(coef(effect)[2],confint(effect)[2,])
  rhs <- if(which_control=="none") "none" else "abundance"
  check <- unlist(relative[relative$control==rhs,c("delta","lo","hi")])
  stopifnot(length(check)==3,max(abs(got-check))<1e-7)
  values[[length(values)+1]] <- data.frame(model=rhs,n=sum(ok),term=c("slope","low","high"),value=got,source=check)
}
output <- do.call(rbind,values)
print(output)
write.table(output,file.path(folder,"long_genes/results/component_check.tsv"), sep="\t",row.names=FALSE,quote=FALSE)
print(sessionInfo())
