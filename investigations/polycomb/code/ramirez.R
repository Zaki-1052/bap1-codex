# investigations/polycomb/code/ramirez.R
# Map transcribed enhancer calls reciprocally using lab development study's two chain files.
suppressPackageStartupMessages({library(rtracklayer);library(data.table)})
setDTthreads(1L)
dst <- file.path(Sys.getenv("PC"),"results")
ref <- file.path(Sys.getenv("WORK"),"reference_data")
src <- file.path(Sys.getenv("PCWORK"),"ramirez")
mm10 <- import.chain(file.path(ref,"mm9ToMm10.over.chain"))
mm9 <- import.chain(file.path(ref,"mm10ToMm9.over.chain"))
read_table <- function(n) fread(na.strings=c("NA","N/A"),file.path(src,paste0("12864_2023_9368_MOESM",n,"_ESM.txt")))
d <- read_table(9L)[Chromosome=="chr9" & End>90000000L & Start<92000000L]
setnames(d,c("mm9_chrom","mm9_start","mm9_end","TE","cluster"))
# One-base start ambiguity does not affect region assignment. Confirm it by repeating with both definitions.
one <- function(rng,chain) {
  m <- liftOver(rng,chain)
  stopifnot(all(lengths(m)==1L))
  unlist(m,use.names=FALSE)
}
mapped <- function(shift){
  g <- GRanges(d$mm9_chrom,IRanges(d$mm9_start+shift,d$mm9_end),strand="+")
  h <- one(g,mm10)
  b <- one(h,mm9)
  stopifnot(all(as.character(seqnames(b))==as.character(seqnames(g))),all(strand(b)==strand(g)),
            all(start(g)==start(b)),all(end(g)==end(b)))
  h
}
y <- mapped(1L)
z <- mapped(0L)
stopifnot(all(start(y)==start(z)+1L),all(end(y)==end(z)),all(strand(y)=="+"))
d[, c("chrom","start","end") := list(as.character(seqnames(y)),start(y)-1L,end(y))]
targets <- read_table(11L)
setnames(targets,c("TE","target","r","p","cerebellar"))
out <- merge(d,targets[,.(TE,target,r,p)],by="TE",all.x=TRUE,allow.cartesian=TRUE)
out[,nominal := r>0 & p<.05]
# Check that P values match two-sided Pearson tests across 12 developmental age points.
p <- with(out, 2*pt(-abs(r)*sqrt(10/(1-r*r)),df=10))
print(max(abs(p-out$p),na.rm=TRUE))
print(out[target %in% c("Zic1","Zic4"),.(TE,chrom,start,end,target,r,p,nominal)])
print(out[target %in% c("Zic1","Zic4"),.(n=.N,n_nominal=sum(nominal)),by=target])
fwrite(out,file.path(dst,"ramirez_zic.tsv"),sep="\t",na="NA")
print(sessionInfo())
