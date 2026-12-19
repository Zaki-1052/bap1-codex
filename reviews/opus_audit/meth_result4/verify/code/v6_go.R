# research/reviews/opus_audit/meth_result4/verify/code/v6_go.R
# Independent check of the section 08 GO-background claim (R4-9). Gene sets are
# built here from the archived gene-body 5mC DMR BED, not from auditor files.
#  A: section 08 as written: name-deduplicated genes, all chromosomes, archived q,
#     hyper = q<.05 & diff>0, enrichGO BP with no universe.
#  B: autosomal hyper genes (BH redone on autosomes), no universe.
#  C: B with universe = all autosomal tested genes (mapped to Entrez).
#  D: one random set of tested genes of the same size, matched on deciles of
#     log10(num_contexts * mean_coverage), universe as C (seed 7).
suppressMessages({library(clusterProfiler); library(org.Mm.eg.db)})
cat("start", format(Sys.time(), tz = "UTC"), "UTC\n")
RES <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/modality/outputs/run-5/outputs_CG/Results"
OUT <- "/data2/codex/research/reviews/opus_audit/meth_result4/verify/results"
b <- read.delim(file.path(RES, "gencode.vM25.mouse.genes.annotation/DMR_20260402_191818/DMR_mc_control__mutant_20260402_191818.bed"),
                colClasses = c(Chromosome = "character"))
# A: section 08 definition
bd <- b[order(b$dmr_qvalue), ]; bd <- bd[!duplicated(bd$Name), ]
hyperA <- unique(bd$Name[bd$dmr_qvalue < 0.05 & bd$mod_difference > 0])
# B/C autosomal
a <- b[b$Chromosome %in% as.character(1:19), ]
a$q <- p.adjust(a$dmr_pvalue, "BH")
hyperB <- unique(a$Name[a$q < 0.05 & a$mod_difference > 0])
tested <- unique(a$Name)
map <- function(s) suppressWarnings(suppressMessages(bitr(s, "SYMBOL", "ENTREZID", OrgDb = org.Mm.eg.db)))
mA <- map(hyperA); mB <- map(hyperB); mU <- map(tested)
cat("hyperA symbols", length(hyperA), "mapped", length(unique(mA$SYMBOL)), "\n")
cat("hyperB symbols", length(hyperB), "mapped", length(unique(mB$SYMBOL)), "\n")
cat("tested symbols", length(tested), "mapped", length(unique(mU$SYMBOL)), "entrez", length(unique(mU$ENTREZID)), "\n")
go <- function(g, u = NULL) {
  args <- list(gene = unique(g), OrgDb = org.Mm.eg.db, ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = FALSE)
  if (!is.null(u)) args$universe <- unique(u)
  r <- do.call(enrichGO, args)
  if (is.null(r)) return(data.frame())
  as.data.frame(r)
}
out <- list()
t0 <- Sys.time(); rA <- go(mA$ENTREZID); cat("A done", nrow(rA), format(Sys.time() - t0), "\n")
rB <- go(mB$ENTREZID); cat("B done", nrow(rB), "\n")
rC <- go(mB$ENTREZID, mU$ENTREZID); cat("C done", nrow(rC), "\n")
set.seed(7)
a$dec <- cut(log10(a$num_contexts * a$mean_coverage), quantile(log10(a$num_contexts * a$mean_coverage), 0:10 / 10), include.lowest = TRUE, labels = FALSE)
ad <- a[!duplicated(a$Name), ]
want <- table(ad$dec[ad$Name %in% hyperB])
pick <- unlist(lapply(names(want), function(d) sample(ad$Name[ad$dec == as.integer(d)], want[[d]])))
mD <- map(pick)
rD <- go(mD$ENTREZID, mU$ENTREZID); cat("D done", nrow(rD), "\n")
rDdef <- go(mD$ENTREZID); cat("D default done", nrow(rDdef), "\n")
summ <- data.frame(analysis = c("A section08 all-chrom no universe", "B autosomal no universe", "C autosomal tested universe",
                                "D matched random, tested universe", "D matched random, no universe"),
                   genes_mapped = c(length(unique(mA$ENTREZID)), length(unique(mB$ENTREZID)), length(unique(mB$ENTREZID)),
                                    length(unique(mD$ENTREZID)), length(unique(mD$ENTREZID))),
                   sig_BP_terms = c(nrow(rA), nrow(rB), nrow(rC), nrow(rD), nrow(rDdef)))
print(summ)
write.table(summ, file.path(OUT, "v6_go_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
top <- head(rB[order(rB$p.adjust), c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust")], 15)
top$in_C <- top$ID %in% rC$ID; top$in_D <- top$ID %in% rD$ID
print(top)
write.table(top, file.path(OUT, "v6_go_top15.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
neuro <- grepl("synap|neuron|axon|dendrit|neurotransmitter", rC$Description, ignore.case = TRUE)
cat("C terms matching neuro pattern:", sum(neuro), "of", nrow(rC), "\n")
cat("end", format(Sys.time(), tz = "UTC"), "UTC\n")
