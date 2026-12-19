# investigations/nanopore/check_map.R
# Independent test of coordinate transform and plus/minus assignment including boundary cases.
suppressPackageStartupMessages({library(rtracklayer)
library(Biostrings)})
tab <- file.path(Sys.getenv("PROJ"), "results")
scratch <- Sys.getenv("TMPDIR")
download <- Sys.getenv("DL")
d <- read.delim(gzfile(file.path(tab, "mapping_check.tsv.gz")), stringsAsFactors = FALSE)
stopifnot(all(nchar(d$word)==8), all(substr(d$word,4,5)=="CG"))
origin <- GRanges(d$chrom,IRanges(d$pos10 - 2L, width = 8L), strand = "+")
target <- GRanges(d$chrom,IRanges(d$pos39 - 2L, width = 8L), strand = ifelse(d$step==1, "+", "-"))
validate <- function(q,dest,name) {
    ch <- import.chain(file.path(scratch,name))
    a <- liftOver(q,ch)
    stopifnot(all(lengths(a)==1L))
    y <- unlist(a,use.names=FALSE)
    stopifnot(all(start(y)==start(dest)),all(end(y)==end(dest)),
              all(as.character(seqnames(y))==as.character(seqnames(dest))),
              all(as.character(strand(y))==as.character(strand(dest))))
}
validate(origin,target,"mm10ToMm39.over.chain")
validate(target,origin,"mm39ToMm10.over.chain")
reference <- TwoBitFile(file.path(download,"mm39.2bit"))
# Request exact site coordinates with explicit plus strand and evaluate the inferred reverse complements separately.
q <- target
strand(q) <- "+"
words <- as.character(getSeq(reference,q))
flip <- which(d$step==-1)
if (length(flip)) words[flip] <- as.character(reverseComplement(DNAStringSet(words[flip])))
stopifnot(all(d$word==words))
result <- as.data.frame(table(chromosome=d$chrom, direction=d$step))
write.table(result,file.path(tab,"rtracklayer.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
print(result)
print(sessionInfo())
