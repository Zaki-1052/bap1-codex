#!/usr/bin/env Rscript
# research/investigations/rna/cell_marker_sensitivity.R
# Sample-level cell-identity and maturation RNA marker scores. These
# signals combine relative cell abundance and cell-intrinsic transcription.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
out <- args[1]
write_tsv <- function(x,name){
  write.table(x,file.path(out,paste0(name,".tsv")),sep="\t",
              row.names=FALSE,quote=FALSE,na="NA")
}
markers <- read.delim(file.path(out,"cell_marker_panels.tsv"))
meta <- read.delim(file.path(out,"public_rnaseq_biology.tsv"))
sex_checks <- read.delim(file.path(out,"workbook_sex_rna_checks.tsv"))
adult_map <- read.delim(file.path(out,"adult_workbook_te_library_matches.tsv"))
targets <- c("Bap1","Tet1","Tet2","Tet3","Dnmt1","Dnmt3a","Dnmt3b","Mecp2",
             "Slc23a1","Slc23a2","Slc2a1","Slc2a3")
sources <- c("adult","adult_te","p12_tads","p12_early_modality")
if(file.exists(file.path(out,"salmon_p12_original_only_unadjusted_normalized_counts.tsv"))) sources <- c(sources,"salmon_p12_original_only")
# Include independent public Salmon output when generated.
if(file.exists(file.path(out,"salmon_p12_unadjusted_normalized_counts.tsv"))) sources <- c(sources,"salmon_p12")
if(file.exists(file.path(out,"salmon_adult_unadjusted_normalized_counts.tsv"))) sources <- c(sources,"salmon_adult")
all_scores <- list()
all_models <- list()
all_genes <- list()
candidate_models <- list()
model_summary <- function(fit,key,source,label,model){
  coef <- summary(fit)$coefficients[key,]
  interval <- confint(fit,key)
  data.frame(source=source,panel_or_gene=label,model=model,
             log2_effect=unname(coef[1]),se=unname(coef[2]),pvalue=unname(coef[4]),
             ci95_low=interval[1],ci95_high=interval[2],
             residual_df=fit$df.residual)
}
for(source in sources){
  if(grepl("^salmon",source)){
    dat <- read.delim(file.path(out,paste0(source,"_unadjusted_normalized_counts.tsv")))
    annot <- read.delim(file.path(out,"gencode_vM10_genes_bed_coordinates.tsv"))
    dat$gene_symbol <- annot$gene_symbol[match(dat$gene_id,annot$gene_id)]
    columns <- grep("^SRR",names(dat),value=TRUE)
  }else{
    dat <- read.delim(file.path(out,paste0(source,"_genes.tsv")))
    columns <- if(source=="adult_te")grep("^normalized_",names(dat),value=TRUE) else
      grep("ctrl|mut",names(dat),value=TRUE)
  }
  # Duplicate symbols cannot identify a single feature.
  dat <- dat[!is.na(dat$gene_symbol) & !duplicated(dat$gene_symbol) &
             !duplicated(dat$gene_symbol,fromLast=TRUE),]
  counts <- as.matrix(dat[,columns])
  rownames(counts) <- dat$gene_symbol
  if(source=="adult_te"){
    samples <- sub("^normalized_","",columns)
    m <- meta[match(samples,meta$public_name),]
  }else if(source=="adult"){
    m <- adult_map[match(columns,adult_map$workbook_sample),]
  }else if(grepl("^salmon",source)){
    m <- meta[match(columns,meta$accession),]
  }else{
    s <- sex_checks[sex_checks$source==source,]
    m <- s[match(columns,s$workbook_sample),]
    stopifnot(all(m$workbook_sample==columns))
    m$condition <- ifelse(grepl("mut",columns),"mut","ctrl")
    m$sex <- factor(m$rna_inferred_sex)
    if(source=="p12_tads" && all(tolower(m$sex_matches_proposed_metadata)=="true")){
      m$age_days <- m$metadata_age_days
      m$public_name <- m$proposed_public_name
    }
  }
  m$condition <- factor(tolower(m$condition),levels=c("ctrl","mut"))
  adult <- source %in% c("adult","adult_te","salmon_adult")
  has_meta <- "age_days" %in% names(m)
  has_sex <- "sex" %in% names(m)
  if(has_meta)m$age <- factor(m$age_days)
  if(adult)m$stratum <- interaction(m$age,m$sex,m$birth_date,m$collection_date,drop=TRUE)
  form_adjusted <- if(adult)y~stratum+condition else if(has_meta)y~age+sex+condition else if(has_sex)y~sex+condition else y~condition
  adjusted_label <- if(source=="p12_tads")"sex_age_provisional_match" else if(source=="p12_early_modality")"sex_adjusted" else "metadata_adjusted"
  score <- list()
  gene_data <- list()
  for(panel in unique(markers$panel)){
    genes <- markers$gene_symbol[markers$panel==panel]
    x <- counts[match(genes,rownames(counts)),,drop=FALSE]
    # Fixed detectability rule for a stable score. Report all marker
    # observations and flag low or absent markers rather than hiding them.
    eligible <- apply(x,1,function(y)all(is.finite(y)) && mean(y)>=10 &&
                       mean(y>0)>=.5)
    for(i in seq_along(genes)){
      gene_data[[paste(panel,genes[i])]] <- data.frame(source=source,panel=panel,
          gene_symbol=genes[i],sample=columns,condition=m$condition,
          normalized_count=x[i,],used_in_score=eligible[i])
    }
    if(!any(eligible)) next
    z <- log2(x[eligible,,drop=FALSE]+1)
    z <- z-rowMeans(z)
    score[[panel]] <- data.frame(panel=panel,sample=columns,score=colMeans(z),
                                n_markers=sum(eligible),
                                genes=paste(genes[eligible],collapse=","))
  }
  all_genes[[source]] <- do.call(rbind,gene_data)
  # Equal weighting of non-granule marker panels. The proxy aggregates
  # relative broad identities, not estimated cell fractions.
  non_target <- c("purkinje","astrocyte","oligodendrocyte","opc","microglia",
                  "vascular","inhibitory")
  available <- intersect(non_target,names(score))
  available <- available[vapply(score[available],function(z)z$n_markers[1]>=2,logical(1))]
  if(length(available)>=4){
    nontarget <- rowMeans(do.call(cbind,lapply(score[available],function(z)z$score)))
    score[["non_target_broad"]] <- data.frame(panel="non_target_broad",sample=columns,
      score=nontarget,n_markers=sum(vapply(score[available],function(z)z$n_markers[1],numeric(1))),
      genes=paste(available,collapse=","))
    for(reference in intersect(c("granule_lineage","granule_mature"),names(score))){
      z <- score[[reference]]
      label <- paste0("non_target_minus_",reference)
      score[[label]] <- data.frame(panel=label,sample=columns,score=nontarget-z$score,
        n_markers=score[["non_target_broad"]]$n_markers[1]+z$n_markers[1],
        genes=paste("non_target_broad minus",reference))
    }
  }
  s <- do.call(rbind,score)
  s$source <- source
  s$condition <- m$condition[match(s$sample,columns)]
  s$public_name <- if(has_meta)m$public_name[match(s$sample,columns)] else NA
  all_scores[[source]] <- s
  summaries <- list()
  for(panel in names(score)){
    m$y <- score[[panel]]$score
    fit <- lm(y~condition,m)
    this <- model_summary(fit,"conditionmut",source,panel,"unadjusted")
    # Sensitivity after leave-one-sample-out, preserving biological library.
    loo <- vapply(seq_len(nrow(m)),function(i)coef(lm(y~condition,m[-i,]))["conditionmut"],numeric(1))
    this$loo_min <- min(loo)
    this$loo_max <- max(loo)
    if(has_sex){
      adjusted <- model_summary(lm(form_adjusted,m),"conditionmut",source,panel,adjusted_label)
      adjusted$loo_min <- adjusted$loo_max <- NA
      this <- rbind(this,adjusted)
    }
    this$n_markers <- score[[panel]]$n_markers[1]
    this$genes <- score[[panel]]$genes[1]
    summaries[[panel]] <- this
  }
  stats <- do.call(rbind,summaries)
  for(model in unique(stats$model)){
    cf <- stats$model==model
    stats$padj_panels <- if(!"padj_panels" %in% names(stats))NA_real_ else stats$padj_panels
    stats$padj_panels[cf] <- p.adjust(stats$pvalue[cf],method="BH")
  }
  all_models[[source]] <- stats
  # Targeted sensitivity of candidate RNA associations to broad marker
  # scores. A marker is downstream of genotype, so this model conditions on
  # potentially biological consequences rather than isolating causal effects.
  if("non_target_minus_granule_lineage" %in% names(score)){
    m$proxy <- score[["non_target_minus_granule_lineage"]]$score
    for(target in intersect(targets,rownames(counts))){
      x <- counts[target,]
      if(any(!is.finite(x)) || mean(x)<1)next
      m$y <- log2(x+1)
      form0 <- form_adjusted
      form1 <- update(form0,.~.+proxy)
      f0 <- lm(form0,m)
      f1 <- lm(form1,m)
      c0 <- model_summary(f0,"conditionmut",source,target,"metadata_baseline")
      c1 <- model_summary(f1,"conditionmut",source,target,"plus_cell_marker_score")
      candidate_models[[paste(source,target)]] <- rbind(c0,c1)
    }
  }
}
write_tsv(do.call(rbind,all_genes),"cell_marker_gene_counts")
write_tsv(do.call(rbind,all_scores),"cell_marker_scores_per_sample")
write_tsv(do.call(rbind,all_models),"cell_marker_panel_sensitivity")
write_tsv(do.call(rbind,candidate_models),"candidate_cell_marker_sensitivity")
