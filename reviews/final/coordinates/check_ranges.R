# reviews/final/coordinates/check_ranges.R
# Match the new BED4 files to GENCODE and the DiffBind source directly.
suppressPackageStartupMessages({library(GenomicRanges);library(rtracklayer)})
lab <- Sys.getenv("LAB_2","/data2/rs_256")
src <- file.path(Sys.getenv("REPOS"),"mariner_hi-c")
base <- file.path(Sys.getenv("RESEARCH"),"reviews/final/coordinates")
f <- file.path(src,"abc/reference/gencode.vM25.annotation.gtf.gz")
# Check GTF starts and ends from the original annotation, independently of
# the shared Python GENCODE table and the modality export.
gtf <- import(f,format="gtf",feature.type="gene")
gtf <- gtf[gtf$gene_type=="protein_coding" & as.character(seqnames(gtf))%in%paste0("chr",1:19)]
stopifnot(!anyDuplicated(gtf$gene_id))
keys <- function(g)paste(seqnames(g),start(g),end(g),sep="/")
for (age in c("P12","adult"))for (type in c("genes","peaks")) {
    id <- paste(age,type,sep="_")
    gr <- import(file.path(base,paste0(id,".bed.gz")),format="BED")
    tab <- read.delim(file.path(base,paste0(id,"_regions.tsv.gz")),quote="",comment.char="")
    stopifnot(nrow(tab)==length(gr),identical(names(tab),c("Chromosome","Start","End","Annotation","Name")),
              all(as.character(seqnames(gr))==paste0("chr",tab$Chromosome)),
              all(start(gr)==tab$Start+1L),all(end(gr)==tab$End))
    if(type=="genes") {
        chosen <- match(gr$name,gtf$gene_id)
        stopifnot(!anyNA(chosen),!anyDuplicated(chosen),all(keys(gr)==keys(gtf[chosen])),
                  all(gtf$gene_name[chosen]==tab$Name))
    } else {
        path <- if(age=="P12")file.path(lab,"workdir/DPA/early/250823_Bap1_early_K119ub/250823_Bap1_early_K119ub_diffbind_results_ap.txt") else
            file.path(src,"peaks/diffbind/K119ub_diffbind_results_summit_appended_ap.txt")
        raw <- read.delim(path,quote="",comment.char="")
        form <- if(age=="P12")"Summit" else "Peak"
        k <- do.call(paste,c(raw[paste0(form,"_",c("Chr","Start","End"))],sep="/"))
        group <- with(raw,ifelse(FDR>=.05,"K119ub_Invariant",ifelse(Fold>0,"K119ub_Up","K119ub_Down")))
        i <- match(keys(gr),k)
        stopifnot(!anyNA(i),!anyDuplicated(keys(gr)),all(tab$Annotation==gr$name),
                  all(gr$name==group[i]))
    }
    cat(id,"verified BED4 and labeled region table",length(gr),"\n")
}
print(sessionInfo())
