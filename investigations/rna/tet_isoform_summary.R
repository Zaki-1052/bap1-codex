#!/usr/bin/env Rscript
# research/investigations/rna/tet_isoform_summary.R
# Animal-level TET 5' feature ratios and targeted abundance sensitivity.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
p <- args[1]
d <- read.delim(file.path(p,"tet_isoform_per_library.tsv"))
m <- read.delim(file.path(p,"public_rnaseq_biology.tsv"))
f <- read.delim(file.path(p,"adult_te_size_factors.tsv"))
d$condition <- factor(d$condition,levels=c("ctrl","mut"))
ix <- match(d$sample,m$public_name)
d$stratum <- interaction(d$age_days,d$sex,m$birth_date[ix],m$collection_date[ix],drop=TRUE)
d$sf <- f$size_factor[match(d$sample,f$sample)]
stopifnot(!anyNA(d$sf),all(d$sf>0),all(d$Tet1_downstream_CDS_depth>0))
# These ratios use genomic-alignment features, independent of transcript
# abundance estimates. Tet1-short is unannotated in GENCODE vM10.
d$Tet1_upstream_vs_downstream <- log2(d$Tet1_long_CDS_depth/d$Tet1_downstream_CDS_depth)
d$Tet3_short_vs_long <- log2((d$Tet3_short_junction_BAM_fragments+.5)/
                            (d$Tet3_long_junction_BAM_fragments+.5))
features <- list()
for(g in c("Tet1_upstream_vs_downstream","Tet3_short_vs_long")){
  d$y <- d[[g]]
  fit <- lm(y~stratum+condition,d)
  ci <- confint(fit,"conditionmut")
  features[[g]] <- data.frame(feature=g,measurement="log2 ratio",
    control_total=NA,mutant_total=NA,control_log2_mean=mean(d$y[d$condition=="ctrl"]),
    mutant_log2_mean=mean(d$y[d$condition=="mut"]),
    log2_effect=unname(coef(fit)["conditionmut"]),ci95_low=ci[1],ci95_high=ci[2],
    pvalue=summary(fit)$coefficients["conditionmut",4])
}
for(g in grep("BAM_fragments",names(d),value=TRUE)){
  # Pseudocount handles sparse zero observations at the diagnostic splice.
  # Per-library size factors from the same adult RNA libraries are applied.
  d$y <- log2(d[[g]]/d$sf+.5)
  fit <- lm(y~stratum+condition,d)
  ci <- confint(fit,"conditionmut")
  features[[g]] <- data.frame(feature=g,measurement="log2(fragment count/sizefactor + .5)",
    control_total=sum(d[[g]][d$condition=="ctrl"]),mutant_total=sum(d[[g]][d$condition=="mut"]),
    control_log2_mean=mean(d$y[d$condition=="ctrl"]),
    mutant_log2_mean=mean(d$y[d$condition=="mut"]),
    log2_effect=unname(coef(fit)["conditionmut"]),ci95_low=ci[1],ci95_high=ci[2],
    pvalue=summary(fit)$coefficients["conditionmut",4])
}
write.table(do.call(rbind,features),file.path(p,"tet_isoform_sensitivity.tsv"),
            row.names=FALSE,quote=FALSE,sep="\t",na="NA")
