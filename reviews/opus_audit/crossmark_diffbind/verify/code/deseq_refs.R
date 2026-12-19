# research/reviews/opus_audit/crossmark_diffbind/verify/code/deseq_refs.R
# Verifier's DESeq2 refit of 4H (H3K27ac in control H3K27me3 peaks) and 4C (H3K27me3 in control
# H3K27ac peaks) on the verifier's own q15/q0 counts, with size factors proportional to different
# references: depth (all autosomal fragments), closure (fragments outside the mark's own peak set),
# local flank (5-20 kb outside the tested peaks), remote (>=50 kb from any peak). DiffBind-like
# fitting: estimateDispersions(fitType="local"), nbinomWaldTest, padj<0.05.
suppressMessages({library(DESeq2)})
args <- commandArgs(TRUE); scr <- args[1]; out <- args[2]; indep <- length(args) >= 3 && args[3] == "indepfilter"  # DiffBind default results() uses independentFiltering=TRUE
cat("start", format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
cls <- read.delim(file.path(scr, "class_counts.tsv"))
res <- list()
for (key in c("4H","4C")) for (q in c("q15","q0")) {
  pk <- read.delim(gzfile(file.path(scr, sprintf("peakcounts_%s_%s.tsv.gz", key, q))), check.names=FALSE)
  mark <- if (key=="4H") "H3K27ac" else "H3K27me3"
  cc <- cls[cls$mark==mark & cls$mapq==q,]
  cc <- cc[order(cc$sample),]
  m <- as.matrix(pk[, cc$sample]); storage.mode(m) <- "integer"
  own <- if (mark=="H3K27ac") cc$ac_peak else cc$me3_peak
  flank <- if (key=="4H") cc$flank_me3 else cc$flank_ac
  refs <- list(depth=cc$total, closure=cc$total-own, flank=flank, remote=cc$remote)
  cd <- data.frame(row.names=cc$sample, genotype=factor(cc$genotype, levels=c("ctrl","mut")), date=factor(cc$date))
  for (rn in names(refs)) for (des in c("g","dg")) {
    dds <- DESeqDataSetFromMatrix(m, cd, if (des=="g") ~genotype else ~date+genotype)
    sf <- refs[[rn]]/exp(mean(log(refs[[rn]])))
    sizeFactors(dds) <- sf
    dds <- estimateDispersions(dds, fitType="local", quiet=TRUE)
    dds <- nbinomWaldTest(dds, quiet=TRUE)
    r <- results(dds, name="genotype_mut_vs_ctrl", independentFiltering=indep)
    p <- r$padj; p[is.na(p)] <- 1
    nc <- counts(dds, normalized=TRUE)
    lr <- log2((rowMeans(nc[, cd$genotype=="mut"])+0.5)/(rowMeans(nc[, cd$genotype=="ctrl"])+0.5))
    res[[length(res)+1]] <- data.frame(panel=key, mapq=q, reference=rn, design=des, n=nrow(m),
      up=sum(p<0.05 & r$log2FoldChange>0), down=sum(p<0.05 & r$log2FoldChange<0),
      median_log2_ratio=round(median(lr),3), frac_pos=round(mean(lr>0),3),
      lab_sig_lost=NA)
    if (rn=="depth" && des=="g") {
      lab <- pk$FDR<=0.05; labup <- lab & pk$Fold>0; labdn <- lab & pk$Fold<0
      cat(key, q, "depth ~g: lab up recovered", sum(labup & p<0.05 & r$log2FoldChange>0), "of", sum(labup),
          "; lab down recovered", sum(labdn & p<0.05 & r$log2FoldChange<0), "of", sum(labdn),
          "; sign flips among lab sig", sum(lab & p<0.05 & sign(r$log2FoldChange)!=sign(pk$Fold)), "\n")
      cat(key, q, "cor(my depth log2 ratio, lab Conc_mut-Conc_ctrl) =", round(cor(lr, pk$Conc_mut-pk$Conc_ctrl),4), "\n")
    }
  }
}
res <- do.call(rbind, res); res$lab_sig_lost <- NULL
print(res, row.names=FALSE)
write.table(res, file.path(out, if (indep) "deseq_refs_verify_indepfilter.tsv" else "deseq_refs_verify.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
cat("size factors (q15) per reference:\n")
for (mark in c("H3K27ac","H3K27me3")) { cc <- cls[cls$mark==mark & cls$mapq=="q15",]; print(cc[order(cc$sample), c("sample","genotype","date","total","ac_peak","me3_peak","flank_me3","flank_ac","remote")], row.names=FALSE) }
cat("end", format(Sys.time(), tz="UTC", usetz=TRUE), "\n")
