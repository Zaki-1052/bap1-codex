# investigations/polycomb/code/residue_gene_check.R
# Verify the matched gene-level findings from the original normalization
# tables. Fit overlap probabilities with glm, independent of Python.
options(warn=1)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L,args%in%c("initial","ub"))
root <- file.path(Sys.getenv("PC"),"results")
rna <- file.path(Sys.getenv("RESEARCH"),"investigations","rna","tables")
readtab <- function(f)read.delim(file.path(root,f),check.names=FALSE)
rd <- function(f)read.delim(file.path(rna,f),check.names=FALSE)
study <- function(f)readtab(paste0("residue_genes_",args,"_",f))
saveout <- function(t,label)write.table(t,file.path(root,paste0("residue_gene_check_",args,"_",label,".tsv")),
                              row.names=FALSE,quote=FALSE,sep="\t")
err <- function(x,y){
  stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)))
  d <- max(abs(x-y))
  if(d>1e-7)stop(sprintf("Difference %.12g",d))
  d
}
a <- study("locations.tsv")
weights <- study("weights.tsv.gz")
reported <- study("rna.tsv")
markers <- study("markers.tsv")
m <- rd("public_rnaseq_biology.tsv")
counts <- rd("salmon_joint_unadjusted_normalized_counts.tsv")
adult <- rd("salmon_joint_adjusted_adult_genotype.tsv")
stopifnot(nrow(a)==760L,nrow(m)==24L,!anyDuplicated(a$id10),!anyDuplicated(m$accession))
focus <- with(a,use_me1<(-.25)&held_me1<(-.25)&use_k>.1&held_k>.1&use_tri<(-.1)&held_tri<(-.1))
stopifnot(identical(focus,a$confirmed=="higher"),sum(focus)==44)
ids <- match(a$id10,adult$gene_id)
stopifnot(all(adult$in_model[ids]),all(adult$gene_id_unversioned[ids]==a$ensembl))
loss <- adult$log2FoldChange[ids]<0&adult$padj[ids]<.05
stopifnot(sum(loss&focus,na.rm=TRUE)==35L,sum(loss&!focus,na.rm=TRUE)==213L)
err(adult$log2FoldChange[ids],a$log2_adult_genotype)
response <- log2(.5+as.matrix(counts[match(a$id10,counts$gene_id),m$accession]))
stopifnot(all(is.finite(response)))
candidate <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=4),c(3L,5L,6L,7L))
keep <- m$stage=="p12"|m$public_name%in%candidate
stopifnot(sum(keep)==18L)
test <- function(s,y,kind){
  info <- data.frame(mut=as.integer(s$condition=="mut"),y=y)
  if(kind=="rna"){
    info$batch <- interaction(s$age_days,s$sex,s$birth_date,s$collection_date,drop=TRUE)
  } else {
    if(length(unique(s$collection))>1L)info$batch <- factor(s$collection)
    if(length(unique(s$sex))>1L)info$sex <- factor(s$sex)
  }
  model <- lm(y~.,info)
  est <- coef(model)['mut']
  ci <- confint(model,"mut")
  c(estimate=unname(est),low=ci[1],high=ci[2],var=vcov(model)['mut','mut'],df=df.residual(model))
}
contrast <- function(early,late){
  point <- unname(late['estimate']-early['estimate'])
  v <- unname(late['var']+early['var'])
  df <- unname(v^2/(early['var']^2/early['df']+late['var']^2/late['df']))
  width <- sqrt(v)*qt(.975,df)
  c(estimate=point,low=point-width,high=point+width,var=v,df=df)
}
result <- list()
coeff <- function(scope,method,assay,arm,region,key,fit,ref,kind){
  validation <- if(is.null(ref)) NA_real_ else err(fit[1:3],c(ref$estimate,ref$low,ref$high))
  data.frame(population=scope,method=method,assay=assay,group=arm,location=region,contrast=key,
     kind=kind,estimate=fit[1],low=fit[2],high=fit[3],df=fit[5],maximum_error=validation)
}
wtest <- list()
for(pop in c("all","located")){
  active <- if(pop=="all")rep(TRUE,nrow(a)) else as.logical(a$at_701)
  d <- a[active,]
  nominate <- focus[active]
  ix <- c("gene_control","ln_length","pos","hidden","gc","atac_c","ac_c","ac_d","ub_c","ub_d")
  # Under the fitted main-effects logit model, weight by the probability
  # of the opposite group and normalize separately for each arm.
  fit <- glm(nominate~.,data=as.data.frame(scale(d[,ix])),family=binomial(),
                    control=glm.control(epsilon=1e-11,maxit=120))
  stopifnot(fit$converged)
  panels <- list()
  if(pop=="located") {
    for(mark in c("early","adult","me1","ac",if(args=="ub")"ub" else NULL)) {
      meta <- readtab(paste0("coding_",mark,"_libraries.tsv"))
      raw <- readtab(paste0("gene_fragment_",mark,"_counts.tsv.gz"))
      levels <- list()
      for(area in c("local","interior","tss")) {
        k <- raw[raw$mode=="map30"&raw$area==area,]
        i <- match(d$ensembl,k$ensembl)
        stopifnot(all(k$ensembl[i]==d$ensembl))
        levels[[area]] <- log2(.025+as.matrix(k[i,meta$key])*1e9/outer(k$bp[i],meta$map30))
      }
      levels$local_minus_tss <- levels$local-levels$tss
      levels$local_minus_interior <- levels$local-levels$interior
      panels[[mark]] <- list(meta=meta,series=levels)
    }
  }
  for(rule in c("direct","matched")){
    wt <- if(rule=="direct")rep(1,nrow(d))else ifelse(nominate,1-fitted(fit),fitted(fit))
    first <- wt*nominate/sum(wt[nominate])
    other <- wt*(!nominate)/sum(wt[!nominate])
    err(c(sum(first),sum(other)),c(1.,1.))
    w <- subset(weights,population==pop & selection=="confirmed"&reference=="others"&method==rule)
    stopifnot(identical(w$id,d$id10))
    wtest[[length(wtest)+1L]] <- data.frame(population=pop,method=rule,n=sum(nominate),
                            higher_error=err(w$higher,first),comparison_error=err(w$comparison,other))
    arms <- list(higher=first,comparison=other,difference=first-other)
    for(k in names(arms)){
      mass <- arms[[k]]
      x <- as.vector(crossprod(mass,response[active,]))
      for(key in c("all","held")){
        take <- if(key=="all")rep(TRUE,nrow(m)) else keep
        line <- list()
        for(stage0 in c("p12","adult")){
          flag <- take&m$stage==stage0
          role <- if(stage0=="p12")"early" else "adult"
          line[[role]] <- test(m[flag,],x[flag],"rna")
        }
        line$adult_minus_early <- contrast(line$early,line$adult)
        for(label in names(line)){
          ref <- subset(reported,population==pop&selection=="confirmed"&reference=="others"&
                      method==rule&library_set==key&arm==k&age==label)
          stopifnot(nrow(ref)==1L)
          result[[length(result)+1L]] <- coeff(pop,rule,"RNA",k,"gene",label,line[[label]],ref,key)
        }
      }
      age <- list()
      for(mark in names(panels)) {
        z <- panels[[mark]]
        for(location0 in names(z$series)){
          value <- as.vector(crossprod(mass,z$series[[location0]]))
          q <- test(z$meta,value,"marker")
          age[[paste(mark,location0)]] <- q
          ref <- NULL
          if(k=="difference") {
            ref <- subset(markers,selection=="confirmed"&reference=="others"&method==rule&
                   scale=="meanlog"&assay==mark&area==location0)
            stopifnot(nrow(ref)==1L)
          }
          result[[length(result)+1L]] <- coeff(pop,rule,mark,k,location0,"genotype",q,ref,"meanlog")
        }
      }
      if(pop=="located")for(loc in names(panels$adult$series)) {
        q <- contrast(age[[paste("early",loc)]],age[[paste("adult",loc)]])
        ref <- NULL
        if(k=="difference"){
          ref <- subset(markers,selection=="confirmed"&reference=="others"&method==rule&
                   scale=="meanlog"&assay=="adult_minus_early"&area==loc)
          stopifnot(nrow(ref)==1L)
        }
        result[[length(result)+1L]] <- coeff(pop,rule,"H3K27me3",k,loc,"adult_minus_early",q,ref,"meanlog")
      }
    }
  }
}
ws <- do.call(rbind,wtest)
checks <- do.call(rbind,result)
saveout(ws,"weights")
saveout(checks,"effects")
cat("Verified weights",max(ws$higher_error,ws$comparison_error),
    "estimates and intervals",sum(!is.na(checks$maximum_error)),
    "maximum discrepancy",max(checks$maximum_error,na.rm=TRUE),"\n")
print(subset(checks,population=="located"&assay=="adult"&method=="matched"))
print(sessionInfo())
