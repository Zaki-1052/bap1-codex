#!/usr/bin/env Rscript
# research/reviews/opus_audit/meth_result4/code/cgi_sex.R
# Which autosomal CGIs does limma call for sex (5mC, asin, design 1+G+B+S, robust trend)? Are they
# driven by near-zero within-group variance (moderation) rather than large sex differences?
suppressPackageStartupMessages(library(limma))
res <- "/data2/codex/research/reviews/opus_audit/meth_result4/results"
ids <- c('evoC-Bap1-ctrl-F','evoC-Bap1-ctrl-F-B2','evoC-Bap1-ctrl-M','evoC-Bap1-ctrl-M-B2',
         'evoC-Bap1-mut-F','evoC-Bap1-mut-F-B2','evoC-Bap1-mut-M','evoC-Bap1-mut-M-B2')
G <- ifelse(grepl("mut", ids), 1, -1); S <- ifelse(grepl("-M", ids), 1, -1); B <- ifelse(grepl("B2", ids), 1, -1)
d <- read.delim(file.path(res, "counts_cgi.tsv.gz"), check.names=FALSE, colClasses=c(Chromosome="character"))
d <- d[d$Chromosome %in% as.character(1:19), ]
n <- as.matrix(d[, paste0(ids, "|n")]); m <- as.matrix(d[, paste0(ids, "|mc")])
f <- m / n; v <- asin(sqrt(f))
good <- rowSums(abs(v - rowMeans(v))) > 1e-12
fit <- eBayes(lmFit(v[good, ], cbind(1, G=G, B=B, S=S)), trend=log10(d$new_sites[good]), robust=TRUE)
q <- p.adjust(fit$p.value[, "S"], "BH")
cat("non-constant CGIs", sum(good), "sex calls", sum(q < .05), "\n")
hit <- which(q < .05)
out <- data.frame(d[good, c("Chromosome","Start","End","new_sites")][hit, ],
                  male_minus_female_pp=100 * (rowMeans(f[good, S > 0][hit, , drop=FALSE]) - rowMeans(f[good, S < 0][hit, , drop=FALSE])),
                  mean_mc_pct=100 * rowMeans(f[good, ][hit, , drop=FALSE]), sigma=fit$sigma[hit], s2post=fit$s2.post[hit], q=q[hit])
out <- out[order(out$q), ]
write.table(out, file.path(res, "cgi_sex_limma_hits.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
print(summary(out$mean_mc_pct)); print(summary(abs(out$male_minus_female_pp)))
cat("hits with mean 5mC < 2%:", sum(out$mean_mc_pct < 2), " hits with |male-female| < 1 pp:", sum(abs(out$male_minus_female_pp) < 1), "\n")
cat("all non-constant CGIs, median sigma", median(fit$sigma), " hits median sigma", median(out$sigma), "\n")
print(head(out, 15))
