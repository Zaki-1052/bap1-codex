# investigations/polycomb/code/normal_verify.R
# Recover the gene-level projections from the original count tables and
# check the age-matched gene comparisons with ordinary linear models in R.
options(warn=1)
root <- file.path(Sys.getenv("PC"),"results")
readtab <- function(path) read.delim(file.path(root,path),check.names=FALSE)
gap <- function(x,y,tol=1e-8) {
  stopifnot(length(x)==length(y),length(x)>0L,all(is.finite(x)),all(is.finite(y)))
  e <- max(abs(x-y))
  if(e>tol) stop(sprintf("Maximum absolute error %.12g across %d entries",e,length(x)))
  e
}
meta <- raw <- list()
loci <- readtab("coding_methyl_forms.tsv.gz")
stopifnot(nrow(loci)==17936L,!anyDuplicated(loci$id),all(as.logical(loci$eligible)))
for(k in c("normal","me1","early","adult")) {
  s <- readtab(paste0("coding_",k,"_libraries.tsv"))
  obs <- subset(readtab(paste0("coding_",k,"_counts.tsv.gz")),mode=="map30"&scope=="coding")
  z <- obs[match(loci$id,obs$id),]
  stopifnot(identical(z$id,loci$id),all(z$bp==loci$retained_bp))
  meta[[k]] <- s
  raw[[k]] <- as.matrix(z[,s$key])
}
stopifnot(identical(meta$normal$condition,c("P12","P12","P94","P94")),
  identical(meta$me1$age,rep(c("P63","P63","P78","P78"),2)),
  all(meta$normal$sex=="male"),all(meta$normal$collection=="2023-08-07"))
genotype <- function(response,s) {
  d <- data.frame(y=response,genotype=as.integer(s$condition=="mut"))
  if(length(unique(s$collection))>1L) d$date <- factor(s$collection)
  if(length(unique(s$sex))>1L) d$sex <- factor(s$sex)
  model <- lm(y~.,d)
  c(unname(coef(model)["genotype"]),as.numeric(confint(model,"genotype")))
}
scope <- function(group) {
  expressed <- as.logical(loci$expressed)
  long <- loci$gene_bp>=100000
  switch(group,all=rep(TRUE,nrow(loci)),short=expressed&!long,expressed=expressed,long=long&expressed,all_long=long)
}
effects <- readtab("normal_course_effects.tsv")
weights <- readtab("normal_matched_weights.tsv.gz")
reported <- readtab("normal_matched_effects.tsv")
checks <- adjusted <- list()
for(group in c("long","short","expressed","all_long","all")) {
  take <- scope(group)
  x <- loci[take,]
  if(group=="long") stopifnot(nrow(x)==1471L)
  for(metric in c("density","half","rank")) {
    series <- list()
    for(k in names(meta)) {
      count <- raw[[k]][take,]
      den <- outer(x$retained_bp,meta[[k]]$map30)/1e9
      series[[k]] <- switch(metric,
          density=log2(count/den+.025),
          half=log2((count+.5)/den),
          # Reproduce the original float order for rank ties, while the
          # two log-scale checks above use an independently formed offset.
          rank=(apply(sweep(count*1e9/x$retained_bp,2,meta[[k]]$map30,"/"),2,rank)-.5)/nrow(x))
    }
    normal <- series$normal
    late <- rowMeans(normal[,3:4])
    delta <- late-rowMeans(normal[,1:2])
    response <- series$me1
    for(pair in c("ordered","exchanged")) {
      # Each normal column is a different library. Swap late-stage labels
      # before forming two contrasts, then take their cross covariance.
      v <- if(pair=="exchanged") 4:3 else 3:4
      a <- cbind(normal[,v[1]]-normal[,1],normal[,v[1]])
      b <- cbind(normal[,v[2]]-normal[,2],normal[,v[2]])
      s <- cov(a,b)
      numerator <- cov(.5*(a+b),response)
      for(method0 in c("observed","cross")) {
        target <- subset(effects,population==group & mode==metric &
                       assignment==pair & method==method0)
        terms <- list()
        if(method0=="observed") {
          terms$age <- coef(lm(response~delta))[2,]
          fit <- coef(lm(response~delta+late))
          terms$age_at_fixed_adult <- fit[2,]
          terms$adult_at_fixed_age <- fit[3,]
        } else {
          if("age"%in%target$term) terms$age <- numerator[1,]/s[1,1]
          if("age_at_fixed_adult"%in%target$term) {
            z <- solve((s+t(s))/2,numerator)
            terms$age_at_fixed_adult <- z[1,]
            terms$adult_at_fixed_age <- z[2,]
          }
        }
        for(j in seq_len(nrow(target))) {
          r <- target[j,]
          estimate <- genotype(terms[[r$term]],meta$me1)
          err <- gap(estimate,c(r$estimate,r$low,r$high))
          checks[[length(checks)+1L]] <- data.frame(group,metric,pair,method=method0,term=r$term,
              n=nrow(x),estimate=estimate[1],maximum_error=err)
        }
      }
    }
    if(group!="long") next
    # Apply each submitted weight vector to the recounted libraries,
    # withholding every control collection used for the H3K27me1 adjustment.
    codes <- subset(weights,population=="long"&scale==metric)
    for(label in unique(codes$rule)) {
      q <- codes[codes$rule==label,]
      stopifnot(identical(x$id,q$id),length(unique(q$held_me1))==1L)
      gap(c(sum(q$upper),sum(q$lower)),c(1.,1.))
      for(k in c("me1","adult","early")) {
        s <- meta[[k]]
        keep <- if(k=="me1"&&q$held_me1[1]!="both") s$age==q$held_me1[1] else rep(TRUE,nrow(s))
        levels <- crossprod(q$upper-q$lower,series[[k]][,keep])
        estimate <- genotype(as.vector(levels),s[keep,])
        r <- subset(reported,population=="long"&scale==metric&rule==label&
                    comparison=="original"&outcome==k)
        stopifnot(nrow(r)==1L)
        err <- gap(estimate,c(r$estimate,r$low,r$high))
        adjusted[[length(adjusted)+1L]] <- data.frame(metric,rule=label,marker=k,
           n_samples=sum(keep),estimate=estimate[1],maximum_error=err)
      }
    }
  }
  cat("Completed",group,nrow(x),"genes\n")
}
confirmed <- do.call(rbind,checks)
validation <- do.call(rbind,adjusted)
stopifnot(nrow(confirmed)==nrow(subset(effects,!population%in%c("sites","interior"))),
          nrow(validation)==nrow(subset(reported,population=="long"&comparison=="original"&outcome!="adult_minus_early")))
for(key in c("confirmed","validation")) {
  z <- get(key)
  cat("Checked",key,nrow(z),"coefficients and intervals. Maximum discrepancy",max(z$maximum_error),"\n")
  write.table(z,file.path(root,paste0("normal_verify_",key,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
}
print(sessionInfo())
