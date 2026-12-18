#!/usr/bin/env Rscript
# research/investigations/rna/isoform_group_ratios.R
# Direct RNA isoform group contrast; TPM ratios avoid between-sample
# library-depth scale. No inferential replicates or novel isoform reconstruction.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
out <- args[1]
ab <- read.delim(file.path(out,"salmon_all_isoform_groups_abundance.tsv"),row.names=1,check.names=FALSE)
meta <- read.delim(file.path(out,"public_rnaseq_biology.tsv"))
stopifnot(all(meta$accession %in% names(ab)))
ab <- as.matrix(ab[,meta$accession])
meta$condition <- factor(meta$condition,levels=c("ctrl","mut"))
meta$stage <- factor(meta$stage,levels=c("p12","adult"))
meta$age <- factor(meta$age_days)
meta$sex <- factor(meta$sex)
meta$stratum <- interaction(meta$age,meta$sex,meta$birth_date,meta$collection_date,drop=TRUE)
meta$adult_mutant <- as.integer(meta$stage=="adult"&meta$condition=="mut")
# Dnmt3a-short may have near-zero counts. Preserve its per-library
# abundance and detection rather than a highly pseudocount-dependent LFC.
meta$Dnmt3a_full_TPM <- ab["Dnmt3a_full_length_908aa",]
meta$Dnmt3a_short_TPM <- ab["Dnmt3a_short_689aa",]
meta$Tet3_full_TPM <- ab["Tet3_full_length_1803aa",]
meta$Tet3_short_TPM <- ab["Tet3_short_1668aa",]
meta$Tet3_log2_short_over_full <- log2((meta$Tet3_short_TPM+.01)/(meta$Tet3_full_TPM+.01))
write.table(meta,file.path(out,"salmon_isoform_abundance_per_library.tsv"),
            row.names=FALSE,quote=FALSE,sep="\t",na="NA")
summ <- list()
for(stage in c("p12","adult")){
  m <- droplevels(meta[meta$stage==stage,])
  fit <- lm(if(stage=="p12") Tet3_log2_short_over_full~age+sex+condition else
           Tet3_log2_short_over_full~stratum+condition,m)
  ci <- confint(fit,"conditionmut")
  summ[[stage]] <- data.frame(contrast=stage,log2_ratio_effect=unname(coef(fit)["conditionmut"]),
    ci95_low=ci[1],ci95_high=ci[2],pvalue=summary(fit)$coefficients["conditionmut",4],
    n_ctrl=sum(m$condition=="ctrl"),n_mut=sum(m$condition=="mut"))
}
fit <- lm(Tet3_log2_short_over_full~stratum+condition+adult_mutant,meta)
ci <- confint(fit,"adult_mutant")
summ[["interaction"]] <- data.frame(contrast="adult_minus_early_genotype_effect_on_ratio",
    log2_ratio_effect=unname(coef(fit)["adult_mutant"]),ci95_low=ci[1],ci95_high=ci[2],
    pvalue=summary(fit)$coefficients["adult_mutant",4],n_ctrl=12,n_mut=12)
write.table(do.call(rbind,summ),file.path(out,"salmon_Tet3_ratio_models.tsv"),
            row.names=FALSE,quote=FALSE,sep="\t")
