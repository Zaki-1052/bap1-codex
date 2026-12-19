# investigations/polycomb/code/methyl_validate.R
# Independent calculations from count tables and exported fixed memberships.
options(warn=1)
root <- Sys.getenv("PC")
read_path <- function(file) read.delim(file,check.names=FALSE)
tab <- function(f) read_path(file.path(root,"results",f))
rna <- function(f) read_path(file.path(root,"../rna/tables",f))
held <- paste0("RNAseqLate",rep(c("Ctrl","Mut"),each=4),c(3,5,6,7))
arms <- c("lowM_lowK","lowM_highK","highM_lowK","highM_highK")
effects <- rbind(lowM_lowK=c(1,0,0,0),lowM_highK=c(0,1,0,0),highM_lowK=c(0,0,1,0),highM_highK=c(0,0,0,1),
                 K_at_lowM=c(-1,1,0,0),K_at_highM=c(0,0,-1,1),M_at_lowK=c(-1,0,1,0),M_at_highK=c(0,-1,0,1),
                 K_average=c(-.5,.5,-.5,.5),M_average=c(-.5,-.5,.5,.5),
                 lowM_highK_minus_highM_lowK=c(0,1,-1,0),high_both_minus_low_both=c(-1,0,0,1),
                 difference_of_differences=c(1,-1,-1,1))
test <- rownames(effects)[9:13]
populations <- c("main","genes")
local <- tab("window_rna_counts.tsv.gz")
local <- local[local$region=="local",]
offsets <- tab("window_rna_metadata.tsv")
r <- rna("public_rnaseq_biology.tsv")
r <- r[match(held,r$public_name),]
regional <- read_path(file.path(root,"../contacts/results/rna_bin_logcpm.tsv.gz"))
quant <- rna("salmon_joint_unadjusted_normalized_counts.tsv")
rna_meta <- data.frame(sample=held,condition=r$condition,collection=paste(r$age_days,r$sex,r$birth_date,r$collection_date))
stopifnot(identical(r$public_name,held),all(r$stage=="adult"),all(rna_meta$collection[1:4]==rna_meta$collection[5:8]))
count_tables <- lapply(c("early","adult"),function(age){
  z <- tab(paste0("raw_",age,"_active_map30.tsv.gz"))
  libs <- tab(paste0("raw_",age,"_samples.tsv"))
  s <- libs[order(libs$condition,libs$rep),]
  stopifnot(all(z$end-z$start==4001),all(s$rep==1:4))
  list(t=z,info=s)
})
names(count_tables) <- c("early","adult")

# Enumerate all labels with the known same number of mutants per stratum.
permutations <- function(s) {
  ages <- split(1:nrow(s),s$collection)
  subsets <- lapply(ages,function(ids){
    k <- sum(s$condition[ids]=="mut")
    stopifnot(length(ids)==2*k)
    combn(ids,k,simplify=FALSE)
  })
  grid <- expand.grid(lapply(subsets,seq_along))
  z <- t(apply(grid,1,function(v){
    use <- unlist(mapply(function(q,j)q[[j]],subsets,as.list(v),SIMPLIFY=FALSE))
    ifelse(seq_len(nrow(s)) %in% use,1/4,-1/4)
  }))
  stopifnot(nrow(z)==24L,all(rowSums(z)==0))
  z
}

get_mark <- function(k,which,scale) {
  if(which %in% names(count_tables)) {
    src <- count_tables[[which]]
    v <- src$t[match(k$landmark,src$t$landmark),]
    stopifnot(all(v$start==k$start),all(v$end==k$end),all(v$chrom==k$chrom))
    s <- src$info
    h <- sweep(as.matrix(v[,s$key]),2,s$map30,"/")*1e6
    info <- data.frame(sample=s$key,condition=s$condition,collection=paste(s$collection_date,s$sex))
  } else {
    info <- rna_meta
    if(which=="rna_exact"){
      v <- local[match(k$landmark,local$landmark),]
      stopifnot(all(v$start==k$start),all(v$end==k$end),all(v$chrom==k$chrom))
      h <- sweep(as.matrix(v[,held]),2,offsets$effective[match(held,offsets$sample)],"/")*1e6
    } else if(which=="rna_25kb"){
      # Numeric coordinates can stringify in scientific notation on the
      # query side. Use integers for both keys and explicitly check positions.
      bin_start <- as.integer(25000*(k$center%/%25000))
      i <- match(paste(k$chrom,bin_start),paste(regional$chrom,as.integer(regional$start)))
      stopifnot(all(regional$chrom[i]==k$chrom),all(regional$start[i]==bin_start))
      stopifnot(!anyNA(i),all(regional$start[i]<=k$center),all(regional$end[i]>k$center))
      h <- as.matrix(regional[i,held])
    } else {
      stopifnot(which=="gene_RNA")
      v <- quant[match(k$id10,quant$gene_id),r$accession]
      h <- log2(as.matrix(v)+.5)
    }
  }
  if(scale=="meanlog" && which %in% c("early","adult","rna_exact")) h <- log2(h+.25)
  stopifnot(all(is.finite(h)),ncol(h)==8)
  list(signal=h,meta=info)
}

memberships <- function(k) {
  bin <- paste(k$chrom,k$center%/%25000)
  x <- as.integer(table(bin)[bin])
  pairs <- integer(nrow(k))
  for(ids in split(seq_len(nrow(k)),k$chrom)){
    pairs[ids] <- findInterval(k$end[ids]-1,sort(k$start[ids]))-findInterval(k$start[ids],sort(k$end[ids]))-1
  }
  stopifnot(all(pairs>=0))
  list(all=rep(1,nrow(k)),unique_bin=as.numeric(x==1),equal_bins=1/x,disjoint=as.numeric(pairs==0))
}

run <- function(){
  fits <- list()
  for(population in populations) {
    key <- tab(paste0("methyl_keys_",population,".tsv"))
    prior <- tab(paste0("methyl_disjoint_",population,"_effects.tsv"))
    stopifnot(all(key$assignments==288),!anyDuplicated(key$landmark))
    labels <- c("adult","early","rna_exact","rna_25kb")
    if(population=="genes") labels <- c(labels,"gene_RNA")
    for(which in labels) for(scale in if(which %in% c("adult","early","rna_exact")) c("ratio","meanlog") else "meanlog"){
      frame <- get_mark(key,which,scale)
      scenarios <- memberships(key)
      if(population=="genes") {
        stopifnot(all(scenarios$unique_bin==1),all(scenarios$disjoint==1))
        scenarios <- scenarios["all"]
      }
      for(scenario in names(scenarios)){
        ww <- as.matrix(key[,arms])*scenarios[[scenario]]
        stopifnot(min(colSums(ww))>0)
        weights <- sweep(ww,2,colSums(ww),"/")
        x <- crossprod(weights,frame$signal)
        if(scale=="ratio") x <- log2(x)
        info <- frame$meta
        info$geno <- as.numeric(info$condition=="mut")
        # All terms are balanced. This sex-by-date coding agrees with the
        # fitted group means, and only the represented strata enter inference.
        perm <- permutations(info)
        values <- effects%*%x
        for(i in seq_len(nrow(values))){
          contrast <- rownames(effects)[i]
          v <- as.numeric(values[i,])
          mod <- lm(v~factor(collection)+geno,data=info)
          beta <- unname(coef(mod)["geno"])
          ci <- confint(mod,"geno")
          fixed <- prior[prior$outcome==which & prior$scale==scale &
                         prior$contrast==contrast & prior$mode!="unique",]
          stopifnot(nrow(fixed)==1L)
          diff <- abs(beta-fixed$estimate)
          if(scenario=="all") stopifnot(diff<1e-8)
          alt <- drop(perm%*%v)
          fits[[length(fits)+1]] <- data.frame(population=population,measurement=which,scale=scale,
            selection=scenario,n=sum(scenarios[[scenario]]>0),contrast=contrast,
            estimate=beta,low=ci[1],high=ci[2],deviation=diff,permutations=length(alt),
            absolute_at_least=sum(abs(alt)>=abs(beta)-1e-9),less_equal=sum(alt<=beta+1e-9),
            greater_equal=sum(alt>=beta-1e-9))
        }
      }
    }
    cat("Data and complete assignment sensitivity checked for",population,"\n")
  }
  x <- do.call(rbind,fits)
  print(aggregate(deviation~population,subset(x,selection=="all"),max))
  print(subset(x,selection=="all" & contrast %in% test & scale=="meanlog"))
  write.table(x,file.path(root,"results","methyl_validation.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
}
print(sessionInfo())
run()

