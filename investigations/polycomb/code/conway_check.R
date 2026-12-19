# investigations/polycomb/code/conway_check.R
# Use the independently counted windows, no Python matrix objects, to
# verify ESC assignments, spike scaling, effects and chromosome intervals.
options(warn=1)
root <- file.path(Sys.getenv("PC"),"results")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L,args %in% c("first","rescue","aj","all","ev"),
          Sys.getenv("CONWAY_REFERENCE")=="full")
readtab <- function(name) read.delim(file.path(root,name),check.names=FALSE,stringsAsFactors=FALSE)
study <- function(name) readtab(paste0("conway_",args,"_",name))
error <- function(x,y,threshold=1e-7) {
  stopifnot(length(x)==length(y),length(x)>0L,all(is.finite(x)),all(is.finite(y)))
  gap <- max(abs(x-y))
  if(gap>threshold) stop(sprintf("Maximum error %.12g over %d entries",gap,length(x)))
  gap
}
labels <- readtab("conway_libraries.tsv")
comparisons <- readtab("conway_pairs.tsv")
depth <- study("qc.tsv")
window <- study("50kb_counts.tsv.gz")
weights <- study("50_all_sites.tsv.gz")
assignment <- study("50_all_assignments.tsv")
effects <- study("50_all_effects.tsv.gz")
samples <- study("50_all_samples.tsv.gz")
labs <- labels[match(depth$gsm,labels$gsm),]
stopifnot(identical(labs$run_accession,depth$run),identical(labs$gsm,depth$gsm),
          identical(labs$input_gsm,depth$input),all(depth$profile=="full"),all(depth$selected==2000000),
          all(window$end-window$start==50000L),all(window$row==seq_len(nrow(window))-1L))
raw <- as.matrix(window[,labs$gsm])
stopifnot(!anyNA(raw),all(raw>=0),identical(colnames(raw),labs$gsm),all(colSums(raw)<=depth$autosomes))
spike <- depth$mouse_only/depth$fly_only
control <- spike[match(depth$input,depth$gsm)]
error(control,depth$control_ratio)
error(spike/control,depth$rx)
rx <- sweep(raw,2,1e6/depth$fly_only/control,"*")
logcpm <- log2(sweep(raw+.5,2,1e6/depth$autosomes,"*"))
column <- function(group,assay) {
  idx <- which(labs$cell==group & labs$mark==assay)
  idx[order(labs$rep[idx])]
}
ev <- function(mark) {
  i <- column("vec_ko",mark)
  j <- column("vec_wt",mark)
  stopifnot(length(i)==2L,length(j)==2L)
  logcpm[,i]-logcpm[,j]
}
d_ub <- rowMeans(ev("ub"))
d_k36 <- ev("di")
active <- as.logical(window$wt_ac)&!as.logical(window$wt_me3)
quiet <- !as.logical(window$genic)&!as.logical(window$wt_me3)
reserved <- window$chrom%in%paste0("chr",seq(3L,19L,4L))
stopifnot(identical(active,as.logical(window$active)),identical(quiet,as.logical(window$quiet)),
          identical(reserved,as.logical(window$held)))
chromosome <- factor(window$chrom)
stopifnot(nlevels(chromosome)==19L)
validate <- list()
checks <- list()
controls <- list()
for(scope in c("active_upper","intergenic_upper")) {
  population <- if(scope=="active_upper")active else quiet
  cut <- median(d_ub[population&!reserved])
  # Mark all exact numerical boundary cases as possible to avoid
  # classifying a log-ratio tie by floating-point evaluation order.
  possible <- population & d_ub>=cut-1e-10
  certain <- population & d_ub>cut+1e-10
  for(recipe in unique(weights$model)) {
    w <- subset(weights,selection==scope&model==recipe)
    if(!identical(sort(unique(w$split)),1:2)) next
    x <- matrix(0.,nrow(window),2L)
    for(j in 1:2) {
      info <- subset(assignment,selection==scope&model==recipe&split==j)
      picked <- subset(w,split==j)
      row <- picked$row+1L
      stopifnot(nrow(info)==1L,all(possible[row]),all(row>=1L),!anyDuplicated(row),
                sum(certain)<=info$n,info$n<=sum(possible))
      high <- picked$high>0
      low <- picked$low>0
      stopifnot(all(xor(high,low)),sum(high)==info$upper,sum(low)==info$lower,
          all(d_k36[row[high],j]>=info$cut3-1e-10),
          all(d_k36[row[low],j]<=info$cut1+1e-10))
      error(c(sum(picked$high),sum(picked$low)),c(1,1))
      v <- picked$high-picked$low
      held <- sum(v*d_k36[row,3L-j])
      err <- error(c(sum(v*d_k36[row,j]),held,sum(v*d_ub[row])),
                   c(info$selection_contrast,info[["repeat"]],info$ub_change))
      x[row,] <- x[row,,drop=FALSE]+.5*as.matrix(picked[,c("high","low")])
      controls[[length(controls)+1L]] <- data.frame(scope,recipe,split=j,
        possible_members=sum(possible),certain_members=sum(certain),n=info$n,
        assigned=sum(v*d_k36[row,j]),held=held,max_error=err)
    }
    error(colSums(x),c(1,1))
    select <- rowSums(x)>0
    y <- x[select,,drop=FALSE]
    cc <- droplevels(chromosome[select])
    stopifnot(nlevels(cc)>=5L)
    for(method in c("ratio","meanlog","rx_difference")) {
      signal <- switch(method,ratio=raw,meanlog=logcpm,rx_difference=rx)[select,,drop=FALSE]
      # Weighted arm means for every library. The ratio removes common library scales.
      age <- function(i) {
        w1 <- y[i,1]/sum(y[i,1])
        w0 <- y[i,2]/sum(y[i,2])
        first <- as.vector(crossprod(w1,signal[i,,drop=FALSE]))
        second <- as.vector(crossprod(w0,signal[i,,drop=FALSE]))
        if(method=="ratio") log2(first/second) else first-second
      }
      full <- age(rep(TRUE,nrow(y)))
      recorded <- subset(samples,population=="all"&selection==scope&model==recipe&summary==method)
      recorded <- recorded[match(labs$gsm,recorded$gsm),]
      stopifnot(identical(labs$gsm,recorded$gsm))
      sample_gap <- error(full,recorded$contrast)
      deleted <- sapply(levels(cc),function(c)age(cc!=c))
      allvals <- cbind(full,deleted)
      for(assay in c("tri","di","ub","input","ac")) {
        result <- list()
        for(j in seq_len(nrow(comparisons))) {
          comp <- comparisons[j,]
          a <- column(comp$first,assay)
          b <- column(comp$second,assay)
          if(!length(a)||!length(b)) next
          stopifnot(length(a)==length(b),all(labs$rep[a]==labs$rep[b]))
          v <- allvals[b,,drop=FALSE]-allvals[a,,drop=FALSE]
          result[[comp$contrast]] <- colMeans(v)
          if(length(a)>1L) for(i in seq_along(a)) result[[paste0(comp$contrast,"_",i)]] <- v[i,]
        }
        if("clone1"%in%names(result))result$E14 <- (result$clone1+result$clone2)/2
        if("AJ"%in%names(result)) {
          result$AJ_minus_E14 <- result$AJ-result$E14
          result$AJ_minus_EV <- result$AJ-result$EV
        }
        if("PCL"%in%names(result)) {
          result$PCL_minus_TCF <- result$PCL-result$TCF
          result$AJ_vs_PCL <- result$AJ_minus_E14-result$PCL_minus_TCF
        }
        if("rescue"%in%names(result))result$rescue_minus_EV <- result$rescue-result$EV
        reported <- subset(effects,population=="all"&selection==scope&model==recipe&
                             summary==method&mark==assay)
        stopifnot(length(result)==nrow(reported),setequal(names(result),reported$contrast))
        for(label in names(result)) {
          r <- reported[reported$contrast==label,]
          v <- result[[label]]
          omit <- v[-1]
          # Var of the n delete-one estimates times (n-1)^2/n.
          n <- length(omit)
          margin <- qt(.975,n-1)*(n-1)*sd(omit)/sqrt(n)
          difference <- error(c(v[1],v[1]-margin,v[1]+margin,min(omit),max(omit)),
                     c(r$estimate,r$chr_low,r$chr_high,r$min_delete,r$max_delete))
          checks[[length(checks)+1L]] <- data.frame(scope,recipe,method,assay,contrast=label,
             estimate=unname(v[1]),n_chromosomes=n,sample_gap=sample_gap,maximum_error=difference)
        }
      }
    }
    cat("Completed",scope,recipe,"\n")
  }
}
e <- do.call(rbind,checks)
z <- do.call(rbind,controls)
stopifnot(nrow(e)>0,nrow(z)>0)
cat("Windows",nrow(window),"assays",nrow(labs),"estimates",nrow(e),"assignment checks",nrow(z),
    "maximum differences",max(e$sample_gap),max(e$maximum_error),max(z$max_error),"\n")
write.table(z,file.path(root,paste0("conway_",args,"_assignment_verification.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
write.table(e,file.path(root,paste0("conway_",args,"_effect_verification.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
print(sessionInfo())
