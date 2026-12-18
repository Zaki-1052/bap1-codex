# research/code/export_reference.R
suppressPackageStartupMessages(library(BSgenome.Mmusculus.UCSC.mm10))
out <- file.path(Sys.getenv("WORK"), "reference_data", "mm10.fa")
stopifnot(!file.exists(out), !file.exists(paste0(out, ".fai")))
main <- paste0("chr", c(1:19, "X", "Y", "M"))
stopifnot(all(main %in% seqnames(Mmusculus)))
for (chr in main) {
    dna <- DNAStringSet(Mmusculus[[chr]])
    names(dna) <- chr
    writeXStringSet(dna, out, append = chr != main[1])
    message(chr, " ", width(dna))
}
print(Rsamtools::indexFa(out))
idx <- Rsamtools::scanFaIndex(out)
stopifnot(identical(as.character(seqnames(idx)), main),
          all(width(idx) == seqlengths(Mmusculus)[main]))
print(find.package("mariner"))
print(packageVersion("mariner"))
print(sessionInfo())
