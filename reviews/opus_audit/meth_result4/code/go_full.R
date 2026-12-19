#!/usr/bin/env Rscript
# research/reviews/opus_audit/meth_result4/code/go_full.R
# Save full GO BP tables for lab hyper genes with default background and with the tested universe
# (same gene sets as go_check.R), and the ranks of neuron-related terms in each.
suppressPackageStartupMessages({library(clusterProfiler); library(org.Mm.eg.db)})
res <- "/data2/codex/research/reviews/opus_audit/meth_result4/results"
pf <- read.delim(file.path(res, "per_feature.tsv.gz"), stringsAsFactors=FALSE)
g <- pf[pf$context == "genes" & pf$mark == "mc", ]
cnt <- read.delim(file.path(res, "counts_genes.tsv.gz"), stringsAsFactors=FALSE, check.names=FALSE, colClasses=c(Chromosome="character"))
g$name <- cnt$name[match(g$row, cnt$row)]
g$lab_up <- g$lab_call == 1 & g$delta > 0
g <- g[!duplicated(g$name), ]
map <- suppressMessages(bitr(unique(g$name), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Mm.eg.db))
map <- map[!duplicated(map$SYMBOL), ]; g$entrez <- map$ENTREZID[match(g$name, map$SYMBOL)]; g <- g[!is.na(g$entrez), ]
d0 <- enrichGO(g$entrez[g$lab_up], OrgDb=org.Mm.eg.db, ont="BP", pAdjustMethod="BH", qvalueCutoff=0.05)@result
d1 <- enrichGO(g$entrez[g$lab_up], OrgDb=org.Mm.eg.db, ont="BP", pAdjustMethod="BH", qvalueCutoff=0.05, universe=g$entrez)@result
for (x in list(list(d0, "go_bp_lab_hyper_default.tsv"), list(d1, "go_bp_lab_hyper_tested_universe.tsv")))
  write.table(x[[1]][, c("ID","Description","GeneRatio","BgRatio","pvalue","p.adjust","qvalue")], file.path(res, x[[2]]), sep="\t", row.names=FALSE, quote=FALSE)
pat <- "synap|neuron|axon|dendrit|neurotransmitter|nervous system"
for (nm in c("default","tested")) {
  d <- if (nm == "default") d0 else d1
  s <- d[d$p.adjust < .05 & d$qvalue < .05, ]
  cat(nm, "significant", nrow(s), "neuro-pattern significant", sum(grepl(pat, s$Description)), "\n")
  print(head(s[grepl(pat, s$Description), c("Description","GeneRatio","BgRatio","p.adjust")], 8))
}
