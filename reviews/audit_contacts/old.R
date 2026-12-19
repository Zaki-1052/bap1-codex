# reviews/audit_contacts/old.R
# Which numerical data fed the original ranking across resolutions?
suppressPackageStartupMessages({library(edgeR);library(data.table)})
setDTthreads(1)
print(sessionInfo())
set.seed(313)
root <- file.path(Sys.getenv("REPOS"),"mariner_hi-c/loops/outputs")
out <- commandArgs(trailingOnly=TRUE)[1]
rows <- list()
for (tag in c("250402-late_outputs","250831-early_outputs")) {
  age <- if (startsWith(tag,"250402")) "adult" else "P13"
  for (k in c(5,10,25)) {
    path <- file.path(root,tag,sprintf("res_%dkb",k))
    edge <- file.path(root,tag,sprintf("edgeR_results_res_%dkb",k),"primary_analysis")
    files <- c(file.path(path,c("05_metadata.rds","06_counts_matrix.rds")),
               file.path(edge,c("edgeR_dge_object.rds","all_results_primary.tsv")))
    print(tools::md5sum(files))
    md <- readRDS(files[1])
    print(md[c("normalization","files","resolution","n_loops","replicate_names","dims")])
    saved <- as.matrix(readRDS(files[2]))
    y <- readRDS(files[3])
    ref <- fread(files[4])
    print(y$samples)
    print(head(y$genes))
    stopifnot(md$normalization=="VC",md$resolution==k*1000,all(md$dims[1:2]==5L),
              md$dims[3]==nrow(saved),identical(unname(md$replicate_names),colnames(y$counts)),
              identical(colnames(y$counts),c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))),
              identical(as.character(y$samples$group),rep(c("ctrl","mut"),each=3)))
    stopifnot(nrow(y$counts)==nrow(ref),identical(rownames(y$counts),ref$loop_id),
              identical(colnames(saved),colnames(y$counts)))
    for (col in c("chr1","start1","end1","chr2","start2","end2"))
        stopifnot(all(y$genes[[col]]==ref[[col]]))
    discrepancy <- max(abs(saved[ref$loop_id,]-y$counts))
    stopifnot(discrepancy<1e-7)
    design <- model.matrix(~group,data=y$samples)
    fit <- glmQLFit(y,design,robust=TRUE)
    reproduced <- topTags(glmQLFTest(fit,coef=2),n=Inf,sort.by="none")$table
    counts <- y$counts
    stat <- data.table(age=age,kb=k,n_input=nrow(saved),n_test=nrow(ref),
       sum_nonint=sum(abs(counts-round(counts))>1e-6),
       n_any_nonint=sum(rowSums(abs(counts-round(counts))>1e-6)>0),
       max_diff_matrix=discrepancy,
       max_diff_fc=max(abs(ref$logFC-reproduced$logFC)),
       max_diff_q=max(abs(ref$FDR-reproduced$FDR)),
       changed_calls=sum((ref$FDR<.05)!=(reproduced$FDR<.05)),
       rho_q=cor(ref$FDR,reproduced$FDR,method="spearman"),
       max_bh_error=max(abs(ref$FDR-p.adjust(ref$PValue,"BH"))))
    print(stat)
    rows[[length(rows)+1L]] <- stat
  }
}
fwrite(rbindlist(rows),file.path(out,"old_input.tsv"),sep="\t")
cat("PASS\n")
