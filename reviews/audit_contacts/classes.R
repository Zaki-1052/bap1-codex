# reviews/audit_contacts/classes.R
# Current 11_annotate.R definitions, calibrated against the old 3x3 spine.
suppressPackageStartupMessages({
    library(GenomicRanges)
    library(TxDb.Mmusculus.UCSC.mm10.knownGene)
    library(data.table)
})
setDTthreads(1L)
print(sessionInfo())
out <- commandArgs(trailingOnly=TRUE)[1]
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
cool <- file.path(lab,"hic/cool")
former <- file.path(cool,"diffhic/diffhic_troubleshoot")
cons <- file.path(lab,"workdir/Func_annotation_v2/subtracted_bedfiles/consensus")
sources <- c(ac=file.path(cons,"Epi/K27ac_ctrl.bed"),me3=file.path(cons,"Epi/K27me3_ctrl.bed"),
             k4me3=file.path(cons,"Epi/K4me3_ctrl.bed"),ctcf=file.path(cons,"CTCF.bed"),
             k4me1=file.path(cool,"mariner_hi-c/peaks/beds/H3K4me1CerebellumLate1.bed"))
print(tools::md5sum(c(sources,file.path(former,"scripts/11_annotate.R"),file.path(former,"scripts/fig2F_loop_fate.py"))))
regions <- lapply(sources,function(p){
   v <- fread(p,header=FALSE,select=1:3)
   GRanges(v[[1]],IRanges(v[[2]]+1L,v[[3]]))
})
ref <- fread(file.path(former,"results/diffhic_3x3_loops_adult_annotated.tsv"))
x <- fread(cmd=paste("gzip -cd",shQuote(file.path(out,"adult_candidates.tsv.gz"))))
tss <- resize(genes(TxDb.Mmusculus.UCSC.mm10.knownGene),1,"start")
arms <- unique(rbind(x[,.(chrom=chr1,start=start1,end=end1)],x[,.(chrom=chr2,start=start2,end=end2)]))
classify <- function(shift) {
    a <- GRanges(arms$chrom,IRanges(arms$start+shift,arms$end))
    marks <- lapply(regions,function(g) overlapsAny(a,g))
    links <- distanceToNearest(a,tss)
    dist <- rep(NA_integer_,length(a))
    dist[queryHits(links)] <- mcols(links)$distance
    near <- !is.na(dist)&dist<=2000
    label <- with(marks,fcase(
        k4me3 & !me3 & near,"Active_Promoter",
        k4me3 & me3 & near,"Bivalent_Promoter",
        !k4me3 & me3 & !ac & near,"Repressed_Promoter",
        me3 & !ac & !near,"Polycomb",
        ac & !near,"Active_Enhancer",
        k4me1 & !ac & !me3 & !near,"Poised_Enhancer",
        ctcf,"CTCF_Site",
        default="Other"))
    return(cbind(arms,as.data.table(marks),data.table(distance=dist,type=label)))
}
z <- classify(0L)
for(i in 1:2){
    a <- ref[,.(chrom=get(paste0("chr",i)),start=get(paste0("start",i)),end=get(paste0("end",i)))]
    l <- z[a,on=.(chrom,start,end)]
    print(table(l$type,ref[[paste0("anchor",i,"_type")]]))
    stopifnot(all(l$type==ref[[paste0("anchor",i,"_type")]]),
              all(l$ctcf==ref[[paste0("anchor",i,"_CTCF")]]),
              all(l$ac==ref[[paste0("anchor",i,"_H3K27ac")]]))
}
bed <- classify(1L)
cat("type change with corrected BED",sum(bed$type!=z$type),"of",nrow(bed),"\n")
bed[,legacy_type:=z$type]
bed[,legacy_ac:=z$ac]
bed[,legacy_ctcf:=z$ctcf]
fwrite(bed,file.path(out,"anchor_labels.tsv.gz"),sep="\t")
cat("PASS\n")
