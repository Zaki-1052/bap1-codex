# investigations/polycomb/code/conway_ev_compare.R
# Check the direct difference between two existing genomic contrasts and
# partition the additive versus relative response at the same weight fits.
root <- file.path(Sys.getenv("PC"),"results")
stopifnot(Sys.getenv("CONWAY_REFERENCE")=="full")
readtab <- function(name) read.delim(file.path(root,paste0("conway_ev_",name)),check.names=FALSE)
writeout <- function(x,name)write.table(x,file.path(root,paste0("conway_ev_",name,".tsv")),
                                    row.names=FALSE,quote=FALSE,sep="\t")
sites <- readtab("50kb_counts.tsv.gz")
weights <- readtab("50_all_all_weights.tsv.gz")
effects <- readtab("50_all_effects.tsv.gz")
meta <- readtab("scales.tsv")
use <- meta[meta$mark=="tri",]
stopifnot(nrow(use)==4L,identical(use$cell,rep(c("vec_wt","vec_ko"),each=2)),
          identical(use$rep,rep(1:2,2)),identical(sites$row,seq_len(nrow(sites))-1L))
raw <- as.matrix(sites[,use$gsm])
rx <- sweep(raw,2,use$rx_factor,"*")
logcpm <- log2(sweep(raw+.5,2,use$cpm_factor,"*"))
scope <- c("active_upper","intergenic_upper")
groups <- sort(unique(sites$chrom))
stopifnot(length(groups)==19L)
names_set <- c("EV_1","EV_2","EV")
flag <- function(type,fit){
  w <- matrix(0.,nrow(sites),2L)
  for(j in 1:2){
    data <- subset(weights,selection==type & model==fit & split==j)
    stopifnot(nrow(data)>0L,!anyDuplicated(data$row),all(data$row+1L<=nrow(w)))
    i <- data$row+1L
    w[i,] <- w[i,,drop=FALSE]+as.matrix(data[,c("high","low")])/2
  }
  stopifnot(max(abs(colSums(w)-1))<1e-9)
  w
}
evaluate <- function(w){
  v <- sweep(w,2,colSums(w),"/")
  z <- crossprod(v,rx)
  start <- z[,1:2]
  end <- z[,3:4]
  change <- end-start
  growth <- end/start-1
  logv <- crossprod(v,logcpm[,3:4]-logcpm[,1:2])
  both <- function(x)c(x,mean(x))
  dif <- function(x)as.numeric(x[1,]-x[2,])
  # For each replicate, H1-H0 = gH * H0. Subtracting gL * L0 gives
  # (gH+gL)/2 * (H0-L0) + (H0+L0)/2 * (gH-gL).
  base_term <- colMeans(growth)*dif(start)
  growth_term <- colMeans(start)*dif(growth)
  stopifnot(max(abs(base_term+growth_term-dif(change)))<1e-9)
  terms <- rbind(ratio=both(dif(log2(1+growth))),meanlog=both(dif(logv)),rx_difference=both(dif(change)),
                 WT_difference=both(dif(start)),WT_component=both(base_term),growth_component=both(growth_term),
                 WT_high=both(start[1,]),WT_low=both(start[2,]),KO_high=both(end[1,]),KO_low=both(end[2,]))
  colnames(terms) <- names_set
  terms
}
sens <- function(w){
  original <- evaluate(w)
  deleted <- sapply(groups,function(ch)as.vector(evaluate(w*(sites$chrom!=ch))))
  cbind(as.vector(original),deleted)
}
bounds <- function(z){
  v <- z[1]
  omitted <- z[-1]
  margin <- qt(.975,18)*18*sd(omitted)/sqrt(19)
  c(estimate=unname(v),low=unname(v-margin),high=unname(v+margin))
}
summary <- details <- overlap <- list()
for(fit in c('raw','local','input','initial')){
  model_weights <- lapply(scope,flag,fit=fit)
  a <- rowSums(model_weights[[1]])>0
  b <- rowSums(model_weights[[2]])>0
  overlap[[fit]] <- data.frame(model=fit,active=sum(a),intergenic=sum(b),joint=sum(a&b))
  values <- lapply(model_weights,sens)
  values[[3]] <- values[[1]]-values[[2]]
  terms <- evaluate(model_weights[[1]])
  keys <- expand.grid(metric=rownames(terms),contrast=colnames(terms),stringsAsFactors=FALSE)
  for(j in seq_along(values)){
    population <- c(scope,"active_minus_intergenic")[j]
    result <- data.frame(model=fit,selection=population,keys,t(apply(values[[j]],1,bounds)))
    if(j<3L){
      test <- effects[effects$selection==population & effects$model==fit & effects$mark=="tri",]
      compound <- function(x,y)paste(x,y)
      id <- match(compound(test$summary,test$contrast),compound(keys$metric,keys$contrast))
      stopifnot(!anyNA(id),nrow(test)==9L)
      gap <- as.matrix(result[id,c("estimate","low","high")])-as.matrix(test[,c("estimate","chr_low","chr_high")])
      stopifnot(max(abs(gap))<1e-7)
    }
    summary[[length(summary)+1L]] <- result
    details[[length(details)+1L]] <- data.frame(model=fit,selection=population,keys,values[[j]][,-1])
  }
}
q <- do.call(rbind,summary)
print(do.call(rbind,overlap))
print(subset(q,model=="local"&contrast=="EV"),row.names=FALSE)
writeout(q,"joint_checks")
writeout(do.call(rbind,details),"joint_omissions")
writeout(do.call(rbind,overlap),"joint_membership")
print(sessionInfo())

