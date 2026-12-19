# investigations/polycomb/code/residue_check.R
# Independently check group effects from mapped adult counts and describe
# the replicated three-measurement cases, including low endpoints.
options(warn=1)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L,args%in%c("initial","ub"))
root <- file.path(Sys.getenv("PC"),"results")
readtab <- function(f)read.delim(file.path(root,f),check.names=FALSE,stringsAsFactors=FALSE)
study <- function(f)readtab(paste0("residue_",args,"_",f))
saveout <- function(t,name)write.table(t,file.path(root,paste0("residue_",args,"_",name,".tsv")),
                               row.names=FALSE,sep="\t",quote=FALSE,na="NA")
gap <- function(x,y,limit=1e-8){
  stopifnot(length(x)==length(y),all(is.finite(x)),all(is.finite(y)))
  diff <- max(abs(x-y))
  if(diff>limit)stop(sprintf("Maximum error %.12g over %d entries",diff,length(x)))
  diff
}
d <- study("sites.tsv.gz")
e <- study("effects.tsv")
s <- study("samples.tsv.gz")
w <- study("weights.tsv.gz")
events <- study("rates.tsv")
first <- study("first_counts.tsv")
stopifnot(length(unique(d$landmark))==4752L,nrow(d)==4752L,sum(d$in_760)==760L,
          !anyDuplicated(d$id10[d$in_760==1]))
flags <- c("gain","loss","large_gain","new_site","above","below","uncertain","untested","negative","positive","no_call")
for(k in flags)d[[k]] <- as.logical(d[[k]])
stopifnot(!anyNA(d[,flags]),sum(d$gain)==1897L,sum(d$loss)==13L,sum(d$new_site)==54L)
samples <- readtab("raw_adult_samples.tsv")
samples <- samples[order(samples$condition,samples$rep),]
counts <- readtab("raw_adult_active_map30.tsv.gz")
c0 <- counts[match(d$landmark,counts$landmark),]
stopifnot(identical(c0$landmark,d$landmark),all(c0$center==d$center),all(c0$chrom==d$chrom))
measure <- as.matrix(c0[,samples$key])
stopifnot(all(rowSums(measure[,1:4])==d$ctrl_total),all(rowSums(measure[,5:8])==d$mut_total))
rates <- sweep(measure,2,samples$map30,"/")*1e6
# The two adult H3K27me3 measurement scales are log of mean counts per
# million and mean of log2 counts per million with the fixed 0.25 offset.
model <- function(v,m){
  stopifnot(identical(m$condition,rep(c("ctrl","mut"),each=4)))
  x <- data.frame(y=v,mut=as.numeric(m$condition=="mut"))
  if(length(unique(m$collection))>1L)x$date <- factor(m$collection)
  if(length(unique(m$sex))>1L)x$sex <- factor(m$sex)
  fit <- lm(y~.,x)
  c(estimate=unname(coef(fit)["mut"]),low=confint(fit,"mut")[1],high=confint(fit,"mut")[2])
}
out <- list()
groups <- unique(s[,c("cut","method","outcome","scale")])
for(i in seq_len(nrow(groups))){
  a <- groups[i,]
  use <- s$cut==a$cut & s$method==a$method & s$outcome==a$outcome & s$scale==a$scale
  obs <- s[use,]
  pick <- w[w$cut==a$cut & w$method==a$method,]
  stopifnot(identical(pick$landmark,d$landmark))
  mass <- as.matrix(pick[,c("higher","lower")])
  gap(colSums(mass),c(1,1))
  error <- gap(obs$higher-obs$lower,obs$contrast)
  if(a$outcome=="adult") {
    stopifnot(identical(obs$sample,samples$key))
    calc <- if(a$scale=="ratio")log2(crossprod(mass,rates)) else crossprod(mass,log2(rates+.25))
    error <- max(error,gap(calc[1,],obs$higher),gap(calc[2,],obs$lower))
    if(a$scale=="meanlog") {
      for(f in flags) {
        test <- events[events$cut==a$cut&events$method==a$method&events$event==f,]
        stopifnot(nrow(test)==1L)
        gap(colSums(mass*d[[f]]),c(test$high_fraction,test$low_fraction))
        gap(colSums((mass>0)*d[[f]]),c(test$high_events,test$low_events))
      }
    }
  }
  term <- e[e$cut==a$cut&e$method==a$method&e$scale==a$scale&e$outcome==a$outcome,]
  stopifnot(nrow(term)==1L)
  check <- model(obs$contrast,obs)
  error <- max(error,gap(check,c(term$estimate,term$low,term$high)))
  for(side in c("higher","lower","contrast")){
    fit <- model(obs[[side]],obs)
    out[[length(out)+1L]] <- data.frame(a,group=side,estimate=fit[1],low=fit[2],high=fit[3],
                control=mean(obs[[side]][1:4]),mutant=mean(obs[[side]][5:8]),validation=error)
  }
}
table <- do.call(rbind,out)
saveout(table,"verified")
cat("Confirmed sample and arm estimates",nrow(table),"maximum error",max(table$validation),"\n")
print(subset(table,cut=="nominal"&method=="adjusted"&group!="contrast"))
profiles <- function(m,t,k,mcut,kcut){
  ok <- m<(-mcut)&t<(-kcut)
  ifelse(ok&k>kcut,"higher",ifelse(ok&k<(-kcut),"lower","other"))
}
for(cut0 in c("sign","twice","nominal")) {
  mcut <- c(sign=0,nominal=.25,twice=.5)[cut0]
  kcut <- c(sign=0,nominal=.1,twice=.2)[cut0]
  nominate <- profiles(d$use_me1,d$use_tri,d$use_k,mcut,kcut)
  held <- profiles(d$held_me1,d$held_tri,d$held_k,mcut,kcut)
  for(label in c("higher","lower","other")){
    sel <- nominate==label
    ref <- subset(first,cut==cut0&arm==label)
    stopifnot(nrow(ref)==1L,sum(sel)==ref$n)
    if(label!="other")stopifnot(sum(sel&held==label)==ref$reselected)
    for(k in flags)stopifnot(sum(sel&d[[k]])==ref[[k]])
  }
}
d$first_arm <- nominate
d$confirmed <- ifelse(nominate==held,nominate,"other")
d$majority <- ifelse(d$verified_higher>72,"higher",ifelse(d$verified_lower>72,"lower","other"))
stopifnot(all(d$verified_higher+d$verified_lower<=144),
          identical(d$profile_all,profiles(d$all_me1,d$all_tri,d$all_k,.25,.1)))
d$increase_below <- d$gain&d$below
d$above_twofold_below <- d$large_gain&d$below
d$any_down_rna <- d$log2_adult_genotype<0
checks <- list()
for(scope in c("sites","genes")){
  base <- if(scope=="sites")rep(TRUE,nrow(d)) else d$in_760==1
  for(k in c("first_arm","confirmed","profile_all","majority"))for(label in c("higher","lower","other")){
    use <- base&d[[k]]==label
    q <- d[use,]
    rec <- data.frame(scope=scope,selection=k,group=label,n=nrow(q),
           median_change=median(q$logFC,na.rm=TRUE),median_control_reads=median(q$ctrl_total),
           median_mutant_reads=median(q$mut_total),median_level=median(q$level,na.rm=TRUE),
           mean_rna_25kb=mean(q$broad_rna))
    for(f in c(flags,"increase_below","above_twofold_below"))rec[[f]] <- sum(q[[f]])
    rec$gene_RNA <- if(scope=="genes")mean(q$log2_adult_genotype) else NA_real_
    rec$negative_RNA <- if(scope=="genes")sum(q$any_down_rna) else NA_integer_
    checks[[length(checks)+1]] <- rec
  }
}
z <- do.call(rbind,checks)
stopifnot(all(z$n==z$gain+z$loss+z$no_call+z$untested),
          all(z$n==z$above+z$below+z$uncertain+z$untested))
saveout(z,"confirmed_counts")
illustration <- d[d$in_760==1,]
# No candidate is selected by K27me3 or RNA. Within each status, order by
# number of three-marker confirmations and then fixed genomic identifier.
illustration$confirmations <- pmax(illustration$verified_higher,illustration$verified_lower)
idx <- order(illustration$confirmed,-illustration$confirmations,illustration$landmark)
saveout(illustration[idx,],"confirmed_genes")
print(subset(z,group!="other"&selection%in%c("confirmed","majority")))
print(sessionInfo())
