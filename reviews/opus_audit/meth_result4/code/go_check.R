#!/usr/bin/env Rscript
# research/reviews/opus_audit/meth_result4/code/go_check.R
# Section 08 check: GO BP enrichment of hypermethylated gene bodies under the lab's call
# (enrichGO, BH, qvalueCutoff .05, no universe = all annotated org.Mm.eg.db genes) versus
#   (a) universe = genes actually tested,
#   (b) random gene sets drawn from tested autosomal genes matched to the hyper set on deciles of
#       log10(total CpG calls per gene) -- the information that drives binomial call rates,
#   (c) pool-level hyper calls (edgeR QL, models.R) with the tested universe.
# Seed 20261219. Outputs results/go_*.tsv.
suppressPackageStartupMessages({library(clusterProfiler); library(org.Mm.eg.db)})
set.seed(20261219)
here <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value=TRUE))), ".."))
res <- file.path(here, "results")
pf <- read.delim(file.path(res, "per_feature.tsv.gz"), stringsAsFactors=FALSE)
g <- pf[pf$context == "genes" & pf$mark == "mc", ]
cnt <- read.delim(file.path(res, "counts_genes.tsv.gz"), stringsAsFactors=FALSE, check.names=FALSE,
                  colClasses=c(Chromosome="character"))
g$name <- cnt$name[match(g$row, cnt$row)]
pm <- read.delim(file.path(res, "pool_models.tsv.gz"), stringsAsFactors=FALSE)
pe <- pm[pm$context == "genes" & pm$chrom_class == "auto" & pm$mark == "mc" & pm$method == "edgeR", ]
g$edger_up <- (pe$q < .05 & pe$beta > 0)[match(g$row, pe$row)]
g$lab_up <- g$lab_call == 1 & g$delta > 0
g <- g[!duplicated(g$name), ]
map <- suppressMessages(bitr(unique(g$name), fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Mm.eg.db))
map <- map[!duplicated(map$SYMBOL), ]
g$entrez <- map$ENTREZID[match(g$name, map$SYMBOL)]
g <- g[!is.na(g$entrez), ]
cat("autosomal tested genes with Entrez IDs:", nrow(g), " lab hyper:", sum(g$lab_up), " edgeR hyper:", sum(g$edger_up), "\n")
g$dec <- cut(g$logN, quantile(g$logN, seq(0, 1, .1)), include.lowest=TRUE, labels=FALSE)
print(table(decile=g$dec, lab_hyper=g$lab_up))

run <- function(genes, universe, label) {
  t0 <- Sys.time()
  e <- if (is.null(universe)) enrichGO(genes, OrgDb=org.Mm.eg.db, ont="BP", pAdjustMethod="BH", qvalueCutoff=0.05)
       else enrichGO(genes, OrgDb=org.Mm.eg.db, ont="BP", pAdjustMethod="BH", qvalueCutoff=0.05, universe=universe)
  r <- if (is.null(e)) data.frame() else e@result
  sig <- if (nrow(r)) r[r$p.adjust < .05 & r$qvalue < .05, ] else r
  cat(label, "genes", length(genes), "significant BP terms", nrow(sig), "secs", round(as.numeric(Sys.time() - t0, units="secs")), "\n")
  list(all=r, sig=sig)
}
uni <- g$entrez
lab_default <- run(g$entrez[g$lab_up], NULL, "lab hyper, default background (as section 08)")
lab_uni <- run(g$entrez[g$lab_up], uni, "lab hyper, tested universe")
edg_uni <- run(g$entrez[g$edger_up], uni, "edgeR hyper, tested universe")
top <- head(lab_default$sig[order(lab_default$sig$p.adjust), c("ID","Description","GeneRatio","BgRatio","p.adjust")], 15)
top$sig_tested_universe <- top$ID %in% lab_uni$sig$ID
top$sig_edger_tested_universe <- top$ID %in% edg_uni$sig$ID

# Information-matched random sets (same count per decile as the lab hyper set).
need <- table(factor(g$dec[g$lab_up], levels=1:10))
nrand <- 12
rand_n <- integer(nrand); hits <- matrix(FALSE, nrow(top), nrand)
for (k in seq_len(nrand)) {
  pick <- unlist(lapply(1:10, function(d) sample(g$entrez[g$dec == d], need[d])))
  r <- run(pick, uni, paste("matched random", k))
  rand_n[k] <- nrow(r$sig)
  hits[, k] <- top$ID %in% r$sig$ID
  # Same random set against the default background, to show the background effect alone.
  if (k <= 3) { r0 <- run(pick, NULL, paste("matched random", k, "default background")) }
}
top$frac_matched_random_sig_tested_universe <- rowMeans(hits)
write.table(top, file.path(res, "go_top_terms.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
summ <- data.frame(analysis=c("lab hyper, default background (section 08)", "lab hyper, tested universe",
                              "edgeR hyper, tested universe", paste0("matched random set ", seq_len(nrand), ", tested universe")),
                   genes=c(sum(g$lab_up), sum(g$lab_up), sum(g$edger_up), rep(sum(g$lab_up), nrand)),
                   significant_terms=c(nrow(lab_default$sig), nrow(lab_uni$sig), nrow(edg_uni$sig), rand_n))
write.table(summ, file.path(res, "go_summary.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
print(summ); print(top)
print(sessionInfo())
