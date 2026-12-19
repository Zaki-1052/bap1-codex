# research/investigations/perturbation_rna/fit_sepp.R
# Independent normal granule-lineage contrasts from donor-level pseudobulks.
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1L)
out <- file.path(args[1], "results")
metadata <- read.delim(file.path(out,"sepp_pseudobulk_samples.tsv"),
                       check.names=FALSE, stringsAsFactors=FALSE)
readcounts <- read.delim(gzfile(file.path(out,"sepp_pseudobulk_counts.tsv.gz")),
                         row.names=1, check.names=FALSE)
stopifnot(setequal(names(readcounts), metadata$sample))
counts <- as.matrix(readcounts)
stopifnot(all(counts >= 0), all(counts == round(counts)), !anyNA(counts))
print(sessionInfo())

# Each list item specifies the biological comparison and grouping. Within-age
# different cell states share donors, so use a donor block for those contrasts.
contrasts <- list(
  P14_vs_P7_all=list(stage1="P7",state1="all_GC",stage2="P14",state2="all_GC",paired=FALSE),
  P14_vs_P7_defined=list(stage1="P7",state1="GC_defined",stage2="P14",state2="GC_defined",paired=FALSE),
  P14_vs_P7_diff2=list(stage1="P7",state1="GC_diff_2",stage2="P14",state2="GC_diff_2",paired=FALSE),
  adult_vs_P14_defined=list(stage1="P14",state1="GC_defined",stage2="adult (9 weeks)",state2="GC_defined",paired=FALSE),
  adult_vs_P14_all=list(stage1="P14",state1="all_GC",stage2="adult (9 weeks)",state2="all_GC",paired=FALSE),
  P14_defined_vs_diff2=list(stage1="P14",state1="GC_diff_2",stage2="P14",state2="GC_defined",paired=TRUE),
  P7_diff2_vs_GCP=list(stage1="P7",state1="GCP",stage2="P7",state2="GC_diff_2",paired=TRUE),
  P4_diff2_vs_GCP=list(stage1="P4",state1="GCP",stage2="P4",state2="GC_diff_2",paired=TRUE),
  P4_diff2_vs_diff1=list(stage1="P4",state1="GC_diff_1",stage2="P4",state2="GC_diff_2",paired=TRUE)
)
all_effects <- list()
all_factors <- list()
for (name in names(contrasts)) {
  spec <- contrasts[[name]]
  left <- which(metadata$stage == spec$stage1 & metadata$state == spec$state1 & metadata$n_nuclei >= 25)
  right <- which(metadata$stage == spec$stage2 & metadata$state == spec$state2 & metadata$n_nuclei >= 25)
  sub <- metadata[c(left,right),]
  sub$group <- factor(rep(c("low","high"), c(length(left),length(right))), levels=c("low","high"))
  if (spec$paired) {
    common <- intersect(sub$donor[sub$group=="low"],sub$donor[sub$group=="high"])
    sub <- sub[sub$donor %in% common,]
    stopifnot(all(table(sub$donor) == 2L))
    design <- model.matrix(~factor(donor)+group, data=sub)
  } else {
    stopifnot(!anyDuplicated(sub$donor))
    design <- model.matrix(~group, data=sub)
  }
  print(name)
  print(sub)
  stopifnot(all(table(sub$group) >= 2), nrow(design) > ncol(design))
  y <- DGEList(counts=counts[,sub$sample], group=sub$group)
  keep <- filterByExpr(y, design=design)
  y <- y[keep,,keep.lib.sizes=FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y, design, robust=TRUE)
  fit <- glmQLFit(y, design, robust=TRUE)
  result <- topTags(glmQLFTest(fit, coef=ncol(design)), n=Inf, sort.by="none")$table
  raw_cpm <- cpm(y)
  log_cpm <- cpm(y,log=TRUE,prior.count=2)
  end1 <- sub$group=="low"
  end2 <- sub$group=="high"
  result$low_cpm <- rowMeans(raw_cpm[,end1,drop=FALSE])
  result$high_cpm <- rowMeans(raw_cpm[,end2,drop=FALSE])
  result$mean_log_difference <- (rowMeans(log_cpm[,end2,drop=FALSE]) -
                                 rowMeans(log_cpm[,end1,drop=FALSE]))
  # Additional v2-only adult comparison is descriptive; it contains just one
  # adult animal and is not given a separate inferential model.
  if (name == "adult_vs_P14_defined") {
    result$v2_only_mean_log_difference <-
      (rowMeans(log_cpm[,end2 & sub$assay=="10x 3' v2",drop=FALSE]) -
       rowMeans(log_cpm[,end1,drop=FALSE]))
    result$v3_only_mean_log_difference <-
      (rowMeans(log_cpm[,end2 & sub$assay=="10x 3' v3",drop=FALSE]) -
       rowMeans(log_cpm[,end1,drop=FALSE]))
  } else {
    result$v2_only_mean_log_difference <- NA
    result$v3_only_mean_log_difference <- NA
  }
  result$contrast <- name
  result$gid <- rownames(result)
  result$n_low <- sum(end1)
  result$n_high <- sum(end2)
  all_effects[[name]] <- result
  sub$contrast <- name
  sub$library_size_after_filter <- y$samples$lib.size
  sub$norm_factor <- y$samples$norm.factors
  all_factors[[name]] <- sub
}
write.table(do.call(rbind, all_effects),
            gzfile(file.path(out,"sepp_normal_development.tsv.gz")),
            row.names=FALSE, quote=FALSE, sep="\t")
write.table(do.call(rbind, all_factors),file.path(out,"sepp_normalization.tsv"),
            row.names=FALSE, quote=FALSE, sep="\t")
