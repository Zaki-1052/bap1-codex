# synthesis/code/label_replay.R
# Independent read-only overlap and R simulation, using the lab's frozen region and loop data.
suppressPackageStartupMessages({library(GenomicRanges); library(data.table)})
print(sessionInfo())
setDTthreads(1)
prior <- "../reviews/synthesis_contacts/data/lab"
readbed <- function(path) {
  d <- fread(cmd=paste('gzip -cd',shQuote(path)),header=FALSE,select=1:3)
  stopifnot(all(d[[3]]>d[[2]]))
  GRanges(d[[1]],IRanges(d[[2]]+1L,d[[3]]))
}
mask <- readbed(file.path(prior,'perm_mask.bed.gz'))
keep <- function(x) x[!overlapsAny(x,mask)]
targets <- c("loops_up","loops_down","loops_invariant")
b <- setNames(lapply(targets,function(k) keep(readbed(file.path("hic",paste0(sub("loops_","",k),".bed.gz"))))),targets)
compare <- fread("hic/compare.tsv")
observed <- fread("hic/marks.csv")
rows <- list()
n_sim <- 1000000L
for (mark in c("K27ac","K27me3","K119ub","ATAC")) {
  x <- fread(cmd=paste("gzip -cd",shQuote(file.path(prior,paste0("adult_",mark,"_fields.tsv.gz")))))
  for (unit in c("annotation","full")) {
    z <- if(unit=="annotation") GRanges(x$seqnames,IRanges(x$start,x$end)) else GRanges(x$seqnames,IRanges(x$Peak_Start,x$Peak_End))
    z$label <- x$label
    z <- keep(z)
    N <- length(z)
    set.seed(42)
    series <- list()
    for(sign in c(1,-1)) {
      group <- paste0(mark,if(sign==1) "_up" else "_down")
      take <- z$label==sign
      m <- sum(take)
      for(tg in targets) {
        hit <- overlapsAny(z,b[[tg]])
        A <- sum(hit); a <- sum(hit&take)
        null <- rhyper(n_sim,A,N-A,m)
        p <- min(1,(2*min(sum(null<=a),sum(null>=a))+1)/(n_sim+1))
        exact <- min(1,2*min(phyper(a,A,N-A,m),phyper(a-1,A,N-A,m,lower.tail=FALSE)))
        effect <- log2((a+.5)*(N-A-m+a+.5)/((m-a+.5)*(A-a+.5)))
        series[[length(series)+1]] <- data.table(query=group,target=tg,geometry=unit,
                    n=m,hits=a,N=N,all_hits=A,OR_log=effect,p_perm=p,exact_p=exact)
      }
    }
    tab <- rbindlist(series)
    tab[,adj:=p.adjust(p_perm,method="BH")]
    tab[,exact_adj:=p.adjust(exact_p,method="BH")]
    rows[[length(rows)+1]] <- tab
  }
}
all <- rbindlist(rows)
d <- merge(all,compare,by=c("query","target","geometry"))
stopifnot(nrow(d)==48,all(d$hits==d$query_hits),all(d$n==d$query_n),all(d$N==d$query_n+d$other_n),
    all(d$all_hits==d$query_hits+d$other_hits),max(abs(d$OR_log-d$log2_OR))<1e-10,
    max(abs(d$exact_adj-d$q_six))<1e-8)
k <- merge(all[geometry=="annotation"],observed,by.x=c("query","target"),by.y=c("QuerySet","TargetSet"))
stopifnot(nrow(k)==24)
print(k[,.(max_p= max(abs(p_perm.x-p_perm.y)),max_BH=max(abs(adj-padj)))])
stopifnot(max(abs(k$p_perm.x-k$p_perm.y))<1e-9, max(abs(k$adj-k$padj))<1e-9)
print(all[query %like% 'K119ub' & target=='loops_up'])
fwrite(all,"hic/replay.tsv",sep="\t")
cat("All 48 exact overlap cells, exact probabilities and observed 24 simulations agree.\n")
