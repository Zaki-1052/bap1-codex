# reviews/final/gst_local_check.R
# Independent GenomicRanges and contingency check of the stricter GST finding.
# Retain only a peak assigned to this symbol that also touches its DNA interval.
suppressPackageStartupMessages(library(GenomicRanges))
here <- file.path(Sys.getenv("RESEARCH"),"reviews/final")
src <- file.path(Sys.getenv("REPOS"),"mariner_hi-c")
read_tsv <- function(f) read.delim(f,quote="",comment.char="",stringsAsFactors=FALSE,check.names=FALSE)
out <- function(d,n) write.table(d,file.path(here,n),sep="\t",row.names=FALSE,quote=FALSE)
auto <- paste0("chr",1:19)
d <- read_tsv(file.path(here,"eligibility_analyzed.tsv.gz"))
truth <- function(x) {
    y <- as.logical(x)
    stopifnot(!anyNA(y))
    y
}
stopifnot(nrow(d)==15348,!anyDuplicated(d$gene),all(truth(d$analysis)),all(truth(d$aligned)))
peak <- read_tsv(file.path(src,"peaks/mecp2/MeCP2_annotated.txt"))
peak <- peak[peak$SYMBOL%in%d$gene & peak$seqnames%in%auto,]
stopifnot(!anyNA(peak$SYMBOL),all(peak$end-peak$start+1L==peak$width),all(peak$width>=401))
cat("GST rows assigned to eligible genes",nrow(peak),"wider than 401 bp",sum(peak$width>401L),"\n")
print(table(width_group=ifelse(peak$width>401L,"wider","401 bp"),peak$FDR<.05))
bed <- function(p) {
    b <- read.delim(p,header=FALSE,quote="",comment.char="")
    b <- b[b[,1]%in%auto,]
    GRanges(factor(b[,1],levels=auto),IRanges(b[,2]+1L,b[,3]))
}
bad <- c(bed(file.path(src,"tads/cre_artifact_blacklist.bed")),bed(file.path(src,"abc/reference/mm10_merged_blacklist.bed")))
G <- GRanges(factor(d$chrom,levels=auto),IRanges(d$start+1L,d$end))
stopifnot(!any(overlapsAny(G,bad)))
P <- GRanges(factor(peak$seqnames,levels=auto),IRanges(peak$start,peak$end))
valid <- !overlapsAny(P,bad)
pairs <- findOverlaps(G,P)
genes <- queryHits(pairs)
idx <- subjectHits(pairs)
same <- d$gene[genes]==peak$SYMBOL[idx] & valid[idx]
stopifnot(all(d$n_local_clean==tabulate(genes[same],nrow(d))))
k <- which(seq_len(nrow(d)) %in% genes[same])
gain <- (peak$FDR<.05 & peak$Fold>0)
j <- genes[same & gain[idx]]
positive <- seq_len(nrow(d))%in%j
stopifnot(all(positive==truth(d$GST_local_clean_gain)),all((seq_len(nrow(d))%in%k)==truth(d$any_local_clean)))
cat("Local assignments wider than 401bp",sum(peak$width[idx[same]]>401L),"of which gains",sum(peak$width[idx[same]]>401L & gain[idx[same]]),"\n")
cat("all genomic intersections",length(pairs),"same assigned gene and unmasked",sum(same),"gain assignments",length(j),"unique gene gains",sum(positive),"eligible",length(k),"\n")
# Independent nearest TSS tie check. Order on genomic start within a symbol.
ranking <- order(peak$SYMBOL,abs(peak$distanceToTSS),peak$start,peak$end)
choice <- ranking[match(d$gene,peak$SYMBOL[ranking])]
stopifnot(all(peak$start[choice]==d$GST_peak_start),all(gain[choice]==truth(d$GST_by_position)))
# Compute the stratified odds ratio with the established base-R function.
y <- truth(d$edge_opposed)[k]
x <- positive[k]
tab <- table(gain=x,opposing=y)
print(tab)
stopifnot(sum(x)==574,sum(x&y)==298,sum(!x)==13988,sum(!x&y)==4398)
bin <- function(x)floor(log2(x))
strata <- interaction(bin(d$n_local_clean[k]),bin(d$width_bp[k]),bin(d$num_contexts[k]),drop=TRUE)
subtab <- table(x,y,strata)
take <- apply(subtab,c(1,3),sum)
drop <- colSums(take>0)<2L
common <- subtab[,,!drop]
eff <- mantelhaen.test(common,correct=FALSE)
print(eff)
ref <- read_tsv(file.path(here,"eligibility_count_sensitivity.tsv"))
ref <- subset(ref,flag=="GST_local_clean_gain" & outcome=="edge_opposed" & strata=="n_local_clean+width_bp+num_contexts")
stopifnot(nrow(ref)==1L,abs(unname(eff$estimate)-ref$mh_or)<1e-7,
          sum(common[2,,])==ref$n_gain,sum(common[1,,])==ref$n_rest)
n <- apply(common,c(1,3),sum)
inverse <- 1/colSums(1/n)
rates <- as.vector((common[,2,]/n)%*%inverse/sum(inverse))*100
stopifnot(max(abs(rates-c(ref$pct_rest,ref$pct_gain)))<1e-7)
cat("raw eligible, total with common strata, number of strata, balanced percentages, odds",length(k),sum(common),sum(!drop),rates,eff$estimate,"\n")
# Use source interval counts and stored sample identifiers for mean effects.
folder <- file.path(Sys.getenv("RESEARCH"),"investigations/counts/results")
data <- read_tsv(file.path(folder,"adult_genes_records.tsv.gz"))
d0 <- d[k,]
key <- function(a)paste(a$chrom,a$start,a$end,sep="@")
a <- match(paste(d0$gene,key(d0)),paste(data$name,key(data)))
stopifnot(!anyNA(a),!anyDuplicated(a))
data <- data[a,]
samples <- read_tsv(file.path(folder,"adult_samples.tsv"))
per_pool <- read_tsv(file.path(here,"eligibility_pools.tsv"))
res <- lapply(c("mc","hmc","modc"),function(z) {
    fields <- function(s)as.matrix(data[,paste0(samples$sample_id,"_",s)])
    pct <- fields(z)/fields("total_c")*100
    change <- colMeans(pct[x,])-colMeans(pct[!x,])
    adj <- cbind(samples,change)
    fit <- lm(change~sex+factor(batch)+condition,data=adj)
    per <- with(adj,tapply(change,list(sex,batch,condition),mean))
    v <- c(per[,,"mutant"]-per[,,"control"])
    old <- subset(per_pool,flag=="GST_local_clean_gain" & mark==z)
    stopifnot(max(abs(sort(old$contrast)-sort(v)))<1.e-7)
    tst <- t.test(v)
    stopifnot(abs(coef(fit)["conditionmutant"]-mean(v))<1.e-7)
    data.frame(mark=z,gap=mean(v),min=min(v),max=max(v),lo=tst$conf.int[1],hi=tst$conf.int[2])
})
v <- do.call(rbind,res)
print(v)
out(v,"eligibility_pool_intervals.tsv")
print(sessionInfo())
