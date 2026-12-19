# reviews/final/panel_recount.R
# Independent verification of the revised Hi-C overlaps using GenomicRanges.
# Enumerate all possible base starts for the alternative spatial expectation.
suppressPackageStartupMessages(library(GenomicRanges))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
binary <- normalizePath(args[1],mustWork=TRUE)
base <- file.path(Sys.getenv("RESEARCH"),"reviews")
input <- file.path(base,"audit_contacts")
out <- file.path(base,"final")
lab <- Sys.getenv("LAB_2","/data2/rs_256")
runs <- file.path(lab,"workdir","overlap","runs")
s1 <- file.path(runs,"261206_TAD_chr1chr2_fix","beds")
s2 <- file.path(runs,"261101_HM_in_loops","beds")
auto <- paste0("chr",1:19)
readtab <- function(file,header=TRUE,...) read.delim(file,check.names=FALSE,stringsAsFactors=FALSE,
    quote="",comment.char="",header=header,...)
save_table <- function(x,name) write.table(x,file.path(out,name),sep="\t",quote=FALSE,row.names=FALSE)
ranges <- function(chr,a,b) {
    stopifnot(all(chr%in%auto), all(is.finite(a)), all(a>=0), all(b>a))
    GRanges(factor(chr,levels=auto),IRanges(a+1L,b))
}
keys <- function(x)paste(as.character(seqnames(x)),start(x),end(x))
bed <- function(path,mask=TRUE) {
    f <- readtab(path,FALSE)
    x <- f[f[,1]%in%auto,]
    g <- ranges(x[,1],x[,2],x[,3])
    if(mask) g <- g[!overlapsAny(g,bad)]
    g
}
bad <- reduce(bed(file.path(lab,"workdir/Func_annotation_v2/mm10_permutation_mask.bed"),FALSE))
read_bed <- function(stage,name,mask=TRUE) bed(file.path(stage,paste0(name,".bed")),mask)
four <- c(ATAC="ATAC_allATAC",K27ac="K27ac",K27me3="K27me3",K119ub="K119ub")
# Assign each original row a status before any intersection.
queries <- list()
for(n in names(four)) {
    raw <- readtab(file.path(Sys.getenv("REPOS"),"mariner_hi-c/peaks/diffbind",
                             paste0(four[n],"_diffbind_results_summit_appended_ap.txt")))
    f <- raw[raw$Peak_Chr%in%auto,]
    a <- with(f,GRanges(factor(Peak_Chr,levels=auto),IRanges(Peak_Start,Peak_End)))
    stopifnot(all(width(a)==f$width), all(is.finite(f$FDR)))
    broad <- width(a)>10000L
    centered <- with(f,Peak_Chr==Summit_Chr & Peak_Start<=Summit_Start & Peak_End>=Summit_End)
    # c is the 1-based central position. The span in BED is [c-1-5000,c-1+5000).
    mid <- ifelse(centered,(f$Summit_Start+f$Summit_End)%/%2L,(start(a)+end(a)+1L)%/%2L)
    a[broad] <- GRanges(factor(f$Peak_Chr[broad],levels=auto),IRanges(mid[broad]-5000L,width=10000L))
    a$up <- f$FDR<.05 & f$Fold>0
    a$down <- f$FDR<.05 & f$Fold<0
    queries[[n]] <- a[!overlapsAny(a,bad)]
}
for(n in c("DEG","TAD")) {
    query <- read_bed(s1,paste0(n,"_all"),mask=n!="TAD")
    for(side in c("up","down")) {
        active <- read_bed(s1,paste(n,side,sep="_"),mask=n!="TAD")
        stopifnot(all(keys(active)%in%keys(query)))
        mcols(query)[[side]] <- keys(query)%in%keys(active)
    }
    queries[[n]] <- query
}
hic <- readtab(file.path(lab,"hic/cool/diffhic/diffhic_troubleshoot/results/diffhic_3x3_loops_adult.tsv"))
stopifnot(nrow(hic)==38053L,all(hic$chr1==hic$chr2),!anyNA(hic$FDR))
arms <- ranges(c(hic$chr1,hic$chr2),c(hic$start1,hic$start2),c(hic$end1,hic$end2))
status <- rep(ifelse(hic$FDR>=.05,"invariant",ifelse(hic$logFC>0,"up","down")),2)
selected <- !overlapsAny(arms,bad)
arms <- arms[selected]
status <- status[selected]
uniq <- unique(arms)
targets <- list()
for(s in c("up","down","invariant")) {
    pos <- arms[status==s]
    mcols(uniq)[[s]] <- keys(uniq)%in%keys(pos)
    targets[[paste0("loops_",s)]] <- reduce(pos)
}
queries$loops <- uniq
f <- readtab(file.path(lab,"hic/Homer_ref/adult_compartments.txt"))
f <- f[f$seqnames%in%auto,]
control <- grep("/ctrl_M[123]/",names(f))
mutant <- grep("/mut_M[123]/",names(f))
stopifnot(length(control)==3,length(mutant)==3)
ctrl <- rowMeans(f[,control])
mut <- rowMeans(f[,mutant])
bins <- ranges(f$seqnames,f$start,f$end)
stopifnot(all(width(bins)==25000L), all(abs(mut-ctrl-f$Difference)<1e-7))
keep <- !overlapsAny(bins,bad)
for(i in c("up","down")) targets[[paste0("TAD_",i)]] <- queries$TAD[mcols(queries$TAD)[[i]]]
states <- list(A_cmpt=ctrl>0,B_cmpt=ctrl<0,PC1_up=mut>ctrl & f$p.adj<.05,PC1_down=mut<ctrl & f$p.adj<.05)
masking <- do.call(rbind,lapply(names(states),function(n) {
    x <- states[[n]]
    before <- bins[x & keep]
    after <- reduce(bins[x])
    after <- after[!overlapsAny(after,bad)]
    # Compare the number of original bins still represented using exact coverage.
    stopifnot(setequal(keys(after), keys(read_bed(s1,n))))
    targets[[n]] <<- before
    data.frame(target=n,bins=sum(x),before=length(before),lost=sum(!overlapsAny(before,after)))
}))
print(masking)
v <- readtab(file.path(input,"domain_checks/mask.tsv"))
stopifnot(all(masking$lost==v$additional_loss[match(masking$target,v$target)]))
# Recalculate all 110 odds and verify the labels assigned to every contributing row.
published <- readtab(file.path(input,"replacement/estimates.tsv"))
membership <- readtab(file.path(input,"replacement/membership.tsv.gz"))
verified <- list()
to_bool <- function(x) {
    z <- as.logical(x)
    stopifnot(!anyNA(z))
    z
}
for(n in names(queries)) {
    a <- queries[[n]]
    b <- membership[membership$assay==n,]
    stopifnot(length(a)==nrow(b),!anyDuplicated(keys(a)))
    i <- match(keys(a),keys(ranges(b$chrom,b$start,b$end)))
    stopifnot(!anyNA(i),!anyDuplicated(i))
    for(side in names(mcols(a))) {
        q <- mcols(a)[[side]]
        stopifnot(all(q==to_bool(b[[side]][i])))
        qn <- paste0(n,"_",side)
        subset <- published[published$query==qn,]
        for(j in seq_len(nrow(subset))) {
            row <- subset[j,]
            tn <- row$target
            y <- overlapsAny(a,targets[[tn]])
            stopifnot(all(y==to_bool(b[[paste0("hit_",tn)]][i])))
            counts <- table(factor(q,c(TRUE,FALSE)),factor(y,c(TRUE,FALSE)))
            stopifnot(counts[1,1]==row$hits,sum(counts[1,])==row$n,
                      counts[2,1]==row$comparison_hits,sum(counts[2,])==row$comparison_n)
            logodds <- log2(counts+.5)
            effect <- sum(diag(logodds))-logodds[1,2]-logodds[2,1]
            stopifnot(abs(effect-row$log2OR)<1e-10)
            verified[[length(verified)+1L]] <- data.frame(panel=row$panel,query=qn,target=tn,
                 n=sum(q),hits=sum(y&q),others=sum(!q),other_hits=sum(y&!q),log2OR=effect)
        }
    }
    cat(n, length(a),"coordinates and assigned overlaps verified\n")
}
v <- do.call(rbind,verified)
stopifnot(nrow(v)==110L,!anyDuplicated(v[,1:3]))
save_table(v,"panel_recount.tsv")
# Test the alternative footprint comparison directly on the staged population.
# Counts with a given width are conditional expectations, not odds ratios.
footprints <- lapply(names(four),function(n)read_bed(s2,paste0(n,"_consensus")))
space <- reduce(do.call(c,footprints))
stopifnot(length(space)==76172L,sum(width(space))==181479731L)
write_bed <- function(g) {
    path <- tempfile()
    write.table(data.frame(chr=as.character(seqnames(g)),from=start(g)-1L,to=end(g)),path,
                row.names=FALSE,col.names=FALSE,quote=FALSE,sep="\t")
    path
}
file_space <- write_bed(space)
ref <- readtab(file.path(input,"checks/spatial.tsv"))
all_q <- setNames(lapply(unique(ref$query),function(n)read_bed(s2,n)),unique(ref$query))
maxw <- max(vapply(all_q,function(x)max(width(x)),integer(1)))
check <- list()
for(target in unique(ref$target)) {
    tg <- reduce(read_bed(s2,target))
    output <- tempfile()
    ok <- system2(binary,c(file_space,write_bed(tg),maxw),stdout=output)
    stopifnot(ok==0)
    bywidth <- readtab(output,FALSE)
    stopifnot(all(bywidth[,1]==seq_len(maxw)),all(bywidth[,2]>0),
              bywidth[1,2]==sum(width(space)),bywidth[1,3]==sum(width(intersect(space,tg))))
    for(n in names(all_q)) {
        q <- all_q[[n]]
        k <- q[overlapsAny(q,space,type="within")]
        expected <- sum(bywidth[width(k),3]/bywidth[width(k),2])
        actual <- sum(overlapsAny(k,tg))
        r <- ref[ref$query==n & ref$target==target,]
        stopifnot(nrow(r)==1L, r$n==length(k),r$hits==actual,abs(expected-r$expected)<1e-7)
        check[[length(check)+1L]] <- data.frame(query=n,target=target,N=length(k),
                actual=actual,expected=expected,log2OE=log2(actual/expected))
    }
}
spatial <- do.call(rbind,check)
stopifnot(nrow(spatial)==24L)
print(spatial)
save_table(spatial,"panel_spatial.tsv")
cat("110 within-assay odds checked, 24 alternative placement expectations checked.\n")
print(sessionInfo())
