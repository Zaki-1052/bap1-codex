# investigations/masking/export.R
# Use reference DNA from the same BSgenome as the autosomal CpG grid with the lab's 66 contigs.
suppressPackageStartupMessages(library(BSgenome.Mmusculus.UCSC.mm10))
ref <- Sys.getenv("LAB_MM10", "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa")
out <- file.path(Sys.getenv("WORK"), "reference_data", "mm10_full","mm10.fa")
temp <- file.path(Sys.getenv("WORK"), "scratch", "masking","new.fa")
lab <- read.delim(paste0(ref, ".fai"), header=FALSE, stringsAsFactors=FALSE)
stopifnot(!file.exists(out), !file.exists(paste0(out,".fai")))
stopifnot(length(unique(lab$V1))==nrow(lab),nrow(lab)==66,all(lab$V1 %in% seqnames(Mmusculus)),
          all(lab$V2==seqlengths(Mmusculus)[lab$V1]))
for (k in seq_len(nrow(lab))) {
    dna <- DNAStringSet(Mmusculus[[lab$V1[k]]])
    names(dna) <- lab$V1[k]
    writeXStringSet(dna,temp,append=k>1)
    message(lab$V1[k]," ",width(dna))
}
print(Rsamtools::indexFa(temp))
idx <- Rsamtools::scanFaIndex(temp)
stopifnot(identical(as.character(seqnames(idx)),lab$V1),all(width(idx)==lab$V2))
stopifnot(file.rename(temp,out), file.rename(paste0(temp,".fai"),paste0(out,".fai")))
print(sessionInfo())
