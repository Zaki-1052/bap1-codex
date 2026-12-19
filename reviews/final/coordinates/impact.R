# reviews/final/coordinates/impact.R
# Follow changed boundaries through the important downstream counts and tests.
suppressPackageStartupMessages(library(limma))
home <- Sys.getenv("RESEARCH")
here <- file.path(home,"reviews/final/coordinates")
src <- file.path(home,"investigations/counts/results")
read_tsv <- function(path)read.delim(path,quote="",comment.char="",check.names=FALSE)
read_here <- function(filename)read_tsv(file.path(here,filename))
write_result <- function(x,file)write.table(x,file.path(here,file),sep="\t",quote=FALSE,row.names=FALSE)
changed <- list()
for(stage in c("adult","P12"))for(unit in c("genes","peaks")) {
    base <- paste(stage,unit,sep="_")
    idx <- read_here(paste0(base,".tsv.gz"))
    r <- read_here(paste0(base,"_effects.tsv.gz"))
    hits <- !is.na(r$original_call) & r$original_call!=r$call
    print(table(stage=stage,unit=unit))
    print(table(r$mark[hits]))
    if(any(hits)) {
        w <- r[hits,]
        q <- idx[match(w$row_id,idx$row_id),]
        stopifnot(all(q$chrom==w$chrom),all(q$zero_based_start==w$zero_based_start))
        w$name <- if(unit=="genes") q$name else q$Annotation
        changed[[base]] <- data.frame(stage,unit,w)
    }
}
write_result(do.call(rbind,changed),"changed_calls.tsv")
samples <- read_tsv(file.path(src,"adult_samples.tsv"))
samples$is_mut <- as.integer(samples$condition=="mutant")
samples$male <- as.integer(samples$sex=="male")
design <- model.matrix(~male+factor(batch)+is_mut,samples)
column <- ncol(design)
get_mat <- function(d,field)as.matrix(d[paste0(samples$sample_id,"_",field)])
# Same pool-level limma model as in the original. Refit the variance trend after
# adding the terminal CpGs. Compare the original testing procedure explicitly.
tost <- function(d,sitecounts) {
    y <- 100*get_mat(d,"modc")/get_mat(d,"total_c")
    keep <- rowSums(abs(y-rowMeans(y)))>1e-12
    fit <- lmFit(y[keep,],design)
    keep[which(keep)[!is.finite(fit$sigma)|fit$sigma<=1e-10]] <- FALSE
    result <- eBayes(lmFit(y[keep,],design),trend=log10(sitecounts[keep]),robust=TRUE)
    diff <- rowMeans(y[,samples$is_mut==1])-rowMeans(y[,samples$is_mut==0])
    b <- result$coefficients[,column]
    stopifnot(max(abs(diff[keep]-b))<1e-8)
    se <- result$stdev.unscaled[,column]*sqrt(result$s2.post)
    df <- result$df.total
    all_q <- function(p) {
        v <- rep(1,nrow(d))
        v[keep] <- p
        p.adjust(v,"BH")
    }
    answer <- data.frame(source_idx=d$source_idx,delta=diff)
    for (t in c(.5,1,2)) {
        left <- pt((b+t)/se,df=df)
        right <- pt((b-t)/se,df=df)
        answer[[paste0("inside_",t)]] <- all_q(pmax(1-left,right))
        answer[[paste0("below_",t)]] <- all_q(left)
        answer[[paste0("above_",t)]] <- all_q(1-right)
    }
    answer
}
old <- read_tsv(file.path(src,"adult_genes_records.tsv.gz"))
original <- read_tsv(file.path(src,"genes_sex_batch_equivalence.tsv.gz"))
gene <- read_here("adult_genes.tsv.gz")
gene <- gene[as.logical(gene$eligible),]
stopifnot(nrow(gene)==20109,all(gene$source_idx==original$source_idx),all(original$source_idx==old$source_idx))
a <- tost(old,old$new_sites)
b <- tost(gene,gene$corrected_sites)
for (key in names(a)[-(1:2)]) {
    oldkey <- sub("_","_q_",paste0(key))
    stopifnot(max(abs(a[[key]]-original[[paste0("total_",oldkey)]]))<1e-7)
}
g <- read_here("adult_genes_effects.tsv.gz")
lookup <- function(z,m,f) {
    dd <- z[z$mark==m,]
    stopifnot(all(dd$source_idx==gene$source_idx))
    dd[[f]]
}
oldopp <- lookup(g,"mc","original_call")==1 & lookup(g,"hmc","original_call")== -1
newopp <- lookup(g,"mc","call")==1 & lookup(g,"hmc","call")== -1
stopifnot(all(oldopp==as.logical(original$edge_opposed)))
compare <- list()
for(version in c("archived","restored")) {
    v <- if(version=="archived")a else b
    choice <- if(version=="archived")oldopp else newopp
    for (t in c(.5,1,2)) {
        yes <- v[[paste0("inside_",t)]]<.05
        lower <- v[[paste0("below_",t)]]<.05
        higher <- v[[paste0("above_",t)]]<.05
        stopifnot(!any(yes & (lower|higher)))
        compare[[length(compare)+1L]] <- data.frame(version,margin=t,n=sum(choice),
              point_inside=sum(choice&abs(v$delta)<t),equivalent=sum(choice&yes),
              above=sum(choice&higher),below=sum(choice&lower),unresolved=sum(choice&!(lower|higher|yes)))
    }
}
out <- do.call(rbind,compare)
print(out)
write_result(out,"equivalence.tsv")
labels <- gene[,c("source_idx","gene_id","name","chrom","start","end","exclusive_end")]
labels$original_joint <- oldopp
labels$new_joint <- newopp
for (k in c("mc","hmc","modc")){
    labels[[paste0(k,"_call")]] <- lookup(g,k,"call")
    labels[[paste0(k,"_delta")]] <- lookup(g,k,"effect")
}
cj <- cbind(labels,b[,-1])
con <- gzfile(file.path(here,"gene_equivalence.tsv.gz"),"wt")
write.table(cj,con,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
close(con)
# Revisit the published early groups while retaining those reference groups.
gg <- read_tsv(file.path(src,"early_screen_membership.tsv.gz"))
i <- match(gg$source_idx,cj$source_idx)
stopifnot(!anyNA(i),all(gg$chrom==cj$chrom[i]),all(gg$start==cj$start[i]),all(gg$name==cj$name[i]))
sub <- cbind(gg[,c("id","group","panel")],cj[i,])
group <- list()
for(n in unique(sub$panel))for (k in 1:5) {
    h <- sub[sub$panel==n & sub$group==k,]
    group[[length(group)+1L]] <- data.frame(panel=n,quintile=k,n=nrow(h),old=sum(h$original_joint),
        corrected=sum(h$new_joint),m=mean(h$mc_delta),h=mean(h$hmc_delta),total=mean(h$modc_delta))
}
reversals <- do.call(rbind,group)
print(reversals)
write_result(reversals,"early_groups.tsv")
# Check the §74 subset against the restored GTF gene endpoints, then re-evaluate
# the GST overlaps themselves on the same autosomal starting set.
suppressPackageStartupMessages(library(GenomicRanges))
d <- read_tsv(file.path(here,"../eligibility_analyzed.tsv.gz"))
i <- match(paste(d$gene,d$chrom,d$start,d$end),paste(cj$name,cj$chrom,cj$start,cj$end))
stopifnot(!anyNA(i),!anyDuplicated(i),all(as.logical(d$edge_opposed)==cj$original_joint[i]))
m <- cj[i,]
auto <- paste0("chr",1:19)
P <- file.path(Sys.getenv("REPOS"),"mariner_hi-c")
peak <- read_tsv(file.path(P,"peaks/mecp2/MeCP2_annotated.txt"))
peak <- peak[peak$seqnames%in%auto & peak$SYMBOL%in%m$name,]
r <- GRanges(factor(peak$seqnames,levels=auto),IRanges(peak$start,peak$end))
bad <- lapply(c("tads/cre_artifact_blacklist.bed","abc/reference/mm10_merged_blacklist.bed"),function(k) {
    x <- read.delim(file.path(P,k),header=FALSE,comment.char="",quote="")
    b <- x[x[,1]%in%auto,]
    GRanges(factor(b[,1],levels=auto),IRanges(b[,2]+1L,b[,3]))
})
mask <- do.call(c,bad)
f <- GRanges(factor(m$chrom,levels=auto),IRanges(m$start+1L,m$exclusive_end))
ok <- !overlapsAny(f,mask)
eligible <- !overlapsAny(r,mask)
pair <- findOverlaps(f,r)
gid <- queryHits(pair)
pid <- subjectHits(pair)
same <- eligible[pid]&ok[gid]&(m$name[gid]==peak$SYMBOL[pid])
hit <- peak$Fold>0&peak$FDR<.05
local <- tabulate(gid[same],nrow(m))
pos <- tabulate(gid[same&hit[pid]],nrow(m))>0
print(table(local>0,as.logical(d$any_local_clean)))
print(table(pos,as.logical(d$GST_local_clean_gain)))
check <- list()
for(state in c("any","local","nearest")) {
    use <- if(state=="local")local>0 else ok
    ix <- which(use)
    x <- switch(state,any=as.logical(d$GST_any_gain),local=pos,nearest=as.logical(d$GST_by_position))[ix]
    y <- m$new_joint[ix]
    mx <- m[ix,]
    groups <- data.frame(state,n_gain=sum(x),joint_gain=sum(x & y),n_rest=sum(!x),joint_rest=sum(!x & y))
    for (field in c("mc_delta","hmc_delta","modc_delta")){
        z <- mx[[field]]
        groups[[field]] <- mean(z[x])-mean(z[!x])
    }
    check[[state]] <- groups
}
report <- do.call(rbind,check)
print(report)
write_result(report,"updated_gst.tsv")
print(sessionInfo())
