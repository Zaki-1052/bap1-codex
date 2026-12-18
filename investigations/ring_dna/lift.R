# investigations/ring_dna/lift.R
# Retain a dyad only if the full two-base interval maps uniquely in both directions.
suppressPackageStartupMessages({
    library(rtracklayer)
    library(data.table)
})
setDTthreads(1L)
wd <- Sys.getenv("WORK")
rd <- file.path(Sys.getenv("RESEARCH"), "investigations/ring_dna/results")
kd <- file.path(wd,"retained/ring_dna")
ref <- file.path(wd,"reference_data")
source9 <- file.path(ref,"mm10ToMm9.over.chain")
source10 <- file.path(ref,"mm9ToMm10.over.chain")
print(tools::md5sum(c(source9,source10)))
c9 <- import.chain(source9)
c10 <- import.chain(source10)
sizes <- read.delim(Sys.getenv("MM9_SIZES","/home/ubuntu/cutruntools/assemblies/chrom.mm9/mm9.chrom.sizes"),
                    header=FALSE,stringsAsFactors=FALSE)
nex <- fread(file.path(Sys.getenv("RESEARCH"),"results/core/cg_completeness.tsv"))
stopifnot(nrow(unique(nex[,.(chrom,n_complete)]))==19L)
do_chr <- function(chrom){
    n <- unique(nex$n_complete[nex$chrom==chrom])
    file <- file.path(kd,paste0(chrom,"_target.bin"))
    stopifnot(length(n)==1L, file.info(file)$size==4*n)
    q <- readBin(file,"integer",n=n,size=4,endian="little")
    stopifnot(length(q)==n, all(diff(q)>0L))
    g <- GRanges(chrom,IRanges(q+1L,width=2L),strand="+")
    dest <- liftOver(g,c9)
    ok <- which(lengths(dest)==1L)
    y <- unlist(dest[ok],use.names=FALSE)
    z <- which(width(y)==2L & as.character(seqnames(y))==chrom)
    id <- ok[z]
    y <- y[z]
    back <- liftOver(y,c10)
    one <- which(lengths(back)==1L)
    g2 <- unlist(back[one],use.names=FALSE)
    exact <- one[width(g2)==2L & as.character(seqnames(g2))==chrom & start(g2)==q[id[one]]+1L &
                 as.character(strand(g2))=="+"]
    ans <- data.table(mm10=q[id[exact]],mm9=start(y[exact])-1L,strand=as.character(strand(y[exact])))
    stopifnot(!anyDuplicated(ans$mm10),!anyDuplicated(ans$mm9),all(ans$mm9>=0L),
              all(ans$mm9+2L<=sizes$V2[sizes$V1==chrom]),all(ans$strand %in% c("+","-")))
    out <- file.path(kd,paste0(chrom,"_align.tsv.gz"))
    fwrite(ans,out,sep="\t")
    pic <- data.table(chr=chrom,common=n,unique=length(ok),syntenic=length(z),reciprocal=nrow(ans),
                      minus=sum(ans$strand=="-"),md5=unname(tools::md5sum(out)))
    print(pic)
    pic
}
allchr <- paste0("chr",1:19)
stats <- rbindlist(lapply(allchr,do_chr))
fwrite(stats,file.path(rd,"reciprocal_lift.tsv"),sep="\t")
print(sessionInfo())
