# research/investigations/perturbation_rna/fit_public.R
# Fit full gene-level RNA contrasts with the published edgeR LRT and a QL sensitivity.
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(1,2,3,4))
out <- file.path(args[1],"results")
measure <- if(length(args)>=3L)args[3] else "exon"
stopifnot(measure %in% c("exon","body","introns"))
nominal_block <- length(args)==4L && args[4]=="nominal_block"
stopifnot(length(args)!=4L || nominal_block)
directory <- if(measure=="exon")"public_de" else paste0("public_de_",measure)
if(nominal_block) directory <- paste0(directory,"_nominal_block")
fit_dir <- file.path(out,directory)
dir.create(fit_dir,showWarnings=FALSE)
meta <- read.delim(file.path(out,"public_contrast_membership.tsv"),
                   stringsAsFactors=FALSE,check.names=FALSE)
# Explicit manual membership established after sample identity verification.
stopifnot(all(meta$condition %in% c("control","perturbed")))
stopifnot(!anyDuplicated(meta[,c("contrast","run_accession")]))
count_file <- if(measure=="exon")"star_counts_primary.tsv.gz" else paste0("body_counts_",measure,".tsv.gz")
mat <- read.delim(gzfile(file.path(out,count_file)),
                  row.names=1,check.names=FALSE)
mat <- as.matrix(mat)
stopifnot(all(mat>=0),!anyNA(mat),all(mat==round(mat)))
print(sessionInfo())
selected <- unique(meta$contrast)
if (length(args)>=2L && args[2]!="all") selected <- selected[selected==args[2]]
if (measure!="exon") selected <- selected[grepl("etv1|top1_2b|slc8a1|^fans_",selected)]
if(nominal_block) selected <- selected[selected %in% c("etv1","etv1_provisional","top1_2b")]
stopifnot(length(selected)>0)
for (name in selected) {
  group <- meta[meta$contrast==name,]
  if (!all(group$run_accession %in% colnames(mat))) {
    print(paste(name,"missing completed raw counts, skipped"))
    next
  }
  group$condition <- factor(group$condition, levels=c("control","perturbed"))
  if(nominal_block){
    # The original numbered sample labels and RNA fingerprint support a
    # technical-block sensitivity only. The biological pairing is unknown.
    control <- group$condition=="control"
    offset <- if(name=="top1_2b")6 else 0
    if(!identical(sort(as.integer(group$rep[control])),as.integer((1:6)+offset)) ||
       !identical(sort(as.integer(group$rep[!control])),1:6)){
      print(paste(name,"nominal replicate labels do not define six blocks, skipped"))
      next
    }
    group$nominal_replicate <- factor(ifelse(control,group$rep-offset,group$rep))
    design <- model.matrix(~nominal_replicate+condition,data=group)
  }else{
    design <- model.matrix(~condition,data=group)
  }
  coefficient <- match("conditionperturbed",colnames(design))
  stopifnot(!is.na(coefficient))
  stopifnot(all(table(group$condition)>=2L),nrow(design)>ncol(design))
  print(name)
  print(group)
  raw <- mat[,group$run_accession,drop=FALSE]
  y <- DGEList(counts=raw,group=group$condition)
  keep <- filterByExpr(y,design=design)
  print(paste("genes tested",sum(keep),"all annotation genes",nrow(raw)))
  y <- y[keep,,keep.lib.sizes=FALSE]
  y <- calcNormFactors(y)
  y <- estimateDisp(y,design,robust=TRUE)
  fit_lrt <- glmFit(y,design)
  fit_ql <- glmQLFit(y,design,robust=TRUE)
  lrt <- topTags(glmLRT(fit_lrt,coef=coefficient),n=Inf,sort.by="none")$table
  ql <- topTags(glmQLFTest(fit_ql,coef=coefficient),n=Inf,sort.by="none")$table
  stopifnot(identical(rownames(lrt),rownames(ql)))
  norm <- cpm(y,normalized.lib.sizes=TRUE)
  lcpm <- cpm(y,normalized.lib.sizes=TRUE,log=TRUE,prior.count=2)
  ctrl <- group$condition=="control"
  k <- !ctrl
  result <- data.frame(gene_id=rownames(lrt),
                       logFC=lrt$logFC, logCPM=lrt$logCPM,
                       LR=lrt$LR,PValue=lrt$PValue,FDR=lrt$FDR,
                       QL_logFC=ql$logFC, QL_F=ql$F,
                       QL_PValue=ql$PValue,QL_FDR=ql$FDR,
                       control_CPM=rowMeans(norm[,ctrl,drop=FALSE]),
                       perturbed_CPM=rowMeans(norm[,k,drop=FALSE]),
                       mean_logCPM_difference=rowMeans(lcpm[,k,drop=FALSE])-
                         rowMeans(lcpm[,ctrl,drop=FALSE]),
                       n_control=sum(ctrl),n_perturbed=sum(k))
  print(paste("LRT q<0.01",sum(result$FDR<.01),"QL q<0.01",sum(result$QL_FDR<.01)))
  write.table(result,gzfile(file.path(fit_dir,paste0(name,"_effects.tsv.gz"))),
              row.names=FALSE,quote=FALSE,sep="\t")
  write.table(cbind(gene_id=rownames(lcpm),as.data.frame(lcpm)),
              gzfile(file.path(fit_dir,paste0(name,"_logCPM.tsv.gz"))),
              row.names=FALSE,quote=FALSE,sep="\t")
  group$raw_assigned_fragments <- colSums(raw)
  group$filtered_assigned_fragments <- y$samples$lib.size
  group$norm_factor <- y$samples$norm.factors
  write.table(group,file.path(fit_dir,paste0(name,"_normalization.tsv")),
              row.names=FALSE,quote=FALSE,sep="\t")
  saveRDS(list(dge=y,design=design,fit_lrt=fit_lrt,fit_ql=fit_ql),
          file.path(fit_dir,paste0(name,"_fit.rds")),compress=TRUE)
}
