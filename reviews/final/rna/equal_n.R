# reviews/final/rna/equal_n.R
# Refit the adjusted and unadjusted DESeq2 models in complete and equal-size cohorts.
suppressPackageStartupMessages({library(tximport);library(DESeq2)})
cores <- as.integer(commandArgs(trailingOnly=TRUE)[1])
stopifnot(is.finite(cores), cores>=1L, cores<=8L)
root <- Sys.getenv("RESEARCH")
src <- file.path(root,"investigations/rna/tables")
out <- file.path(root,"reviews/final/rna")
scratch <- file.path(Sys.getenv("WORK"),"scratch/review_rna")
dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
metadata <- function(name)read.delim(file.path(src,paste0(name,".tsv")),check.names=FALSE,quote="",comment.char="")
print(sessionInfo())
md <- metadata("public_rnaseq_biology")
md$condition <- factor(md$condition,levels=c("ctrl","mut"))
md$sex <- factor(md$sex)
md$age <- factor(md$age_days)
md$stratum <- interaction(md$age,md$sex,md$birth_date,md$collection_date,drop=TRUE)
md$num <- as.integer(sub(".*([1-7])$","\\1",md$public_name))
rownames(md) <- md$accession
stopifnot(!anyNA(md$num),!anyDuplicated(md$accession),nrow(md)==24)
print(with(md,table(stratum,condition)))
late <- md[md$stage=="adult",]
stopifnot(all(table(late$num,late$condition)==1L),all(tapply(late$stratum,late$num,function(x) length(unique(x)))==1))
qc <- metadata("public_salmon_qc")
files <- setNames(file.path(Sys.getenv("WORK"),"retained/rna/public_salmon",md$accession,"quant.sf"),md$accession)
stopifnot(all(file.exists(files)),all(qc$library_types=="ISR"),all(qc$processed_pairs==qc$archive_read_pairs))
for(id in names(files)) {
    sig <- strsplit(system2("sha256sum",shQuote(files[id]),stdout=TRUE)," +")[[1]][1]
    stopifnot(sig==qc$quant_sf_sha256[match(id,qc$accession)])
}
tx <- metadata("gencode_vM10_transcript_gene")
all <- tximport(files,type="salmon",tx2gene=tx[,c("transcript_id","gene_id")],countsFromAbundance="no")
stopifnot(identical(colnames(all$length),md$accession))
for (key in c("counts","length")){
    prev <- metadata(paste0("salmon_all_",if(key=="counts")"estimated_gene_fragments" else "gene_effective_lengths"))
    stopifnot(identical(rownames(all[[key]]),prev$gene_id),identical(names(prev)[-1],md$accession))
    err <- max(abs(all[[key]]-as.matrix(prev[,-1])))
    cat("Max prior",key,"difference",err,"\n")
    stopifnot(is.finite(err),err<1e-6)
}
# For the same-family sensitivity retain a fixed set with >=50 assigned
# fragments per library on average at both stages. Filter on all genotypes.
ann <- metadata("gencode_vM10_genes_bed_coordinates")
ann <- ann[match(rownames(all$counts),ann$gene_id),]
stopifnot(all(ann$gene_id==rownames(all$counts)))
eligible <- ann$chrom%in%paste0("chr",1:19) & rowMeans(all$counts[,md$stage=="adult"])>=50 &
    rowMeans(all$counts[,md$stage=="p12"])>=50
common <- ann$gene_id[eligible]
write.table(data.frame(gene_id=common),file.path(out,"common_counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("Common genes",length(common),"\n")
scenarios <- list(early=md[md$stage=="p12",],adult=late)
for (i in combn(1:7,5,simplify=FALSE)){
    scenarios[[paste0("adult_",paste0(i,collapse=""))]] <- late[late$num%in%i,]
}
stopifnot(length(scenarios)==23)
threshold <- log2(1.5)

run_fit <- function(id) {
    m <- droplevels(scenarios[[id]])
    stopifnot(all(table(m$condition)==if(id=="adult")7 else 5))
    t <- all
    for(key in c("counts","abundance","length"))t[[key]] <- all[[key]][,m$accession,drop=FALSE]
    rows <- list()
    checks <- list()
    for(type in c("adjusted","unadjusted")) {
        form <- if(type=="unadjusted") ~condition else if(id=="early") ~age+sex+condition else ~stratum+condition
        x <- model.matrix(form,m)
        stopifnot(qr(x)$rank==ncol(x))
        y <- DESeqDataSetFromTximport(t,m,form)
        y <- y[rowSums(counts(y))>=10,]
        y <- DESeq(y,quiet=TRUE)
        contrast <- c("condition","mut","ctrl")
        r <- as.data.frame(results(y,contrast=contrast))
        bounded <- as.data.frame(results(y,contrast=contrast,lfcThreshold=threshold,altHypothesis="greaterAbs"))
        stopifnot(identical(rownames(r),rownames(bounded)))
        if(id%in%c("early","adult")) {
            ref <- metadata(paste0("salmon_",if(id=="early") "p12_all_import" else "adult","_",type,"_genes"))
            ix <- match(rownames(r),ref$gene_id)
            stopifnot(!anyNA(ix),all(ref$in_model[ix]),sum(ref$in_model)==nrow(r))
            dif <- vapply(c("baseMean","log2FoldChange","pvalue","padj"),function(k) {
                stopifnot(all(is.na(r[[k]])==is.na(ref[[k]][ix])))
                max(abs(r[[k]]-ref[[k]][ix]),na.rm=TRUE)
            },numeric(1))
            print(dif)
            stopifnot(all(dif<1.e-6))
            checks[[type]] <- data.frame(model=type,stage=id,field=names(dif),max_difference=unname(dif))
        }
        key <- data.frame(gene_id=rownames(r),logFC=r$log2FoldChange,SE=r$lfcSE,p=r$pvalue,q=r$padj,
                        bounded_p=bounded$pvalue,bounded_q=bounded$padj)
        for(scope in c("standard","common")) {
            if(scope=="common"){
                v <- key[match(common,key$gene_id),]
                for(k in c("p","bounded_p")) {
                    active <- !is.na(v[[k]])
                    v[[k]][!active] <- 1.
                }
                v$q <- p.adjust(v$p,"BH")
                v$bounded_q <- p.adjust(v$bounded_p,"BH")
            }else v <- key
            for(set in c("q_only","q_and_1.5_fold","test_1.5_fold")){
                keep <- switch(set,q_only=v$q<.05,q_and_1.5_fold=v$q<.05&abs(v$logFC)>threshold,
                             test_1.5_fold=v$bounded_q<.05)
                keep[is.na(keep)] <- FALSE
                stopifnot(all(is.finite(v$logFC[keep])))
                rows[[length(rows)+1L]] <- data.frame(id,model=type,scope,criterion=set,per_group=nrow(m)/2,
                      df=nrow(x)-ncol(x),denominator=nrow(v),valid_q=sum(!is.na(v$q)),n=sum(keep),
                      up=sum(v$logFC[keep]>0),down=sum(v$logFC[keep]<0))
            }
        }
        path <- file.path(scratch,paste0(id,"_",type,".tsv.gz"))
        h <- gzfile(path,"wt")
        write.table(key,h,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
        close(h)
    }
    cat(id,"finished",as.character(Sys.time()),"\n")
    list(value=do.call(rbind,rows),check=do.call(rbind,checks))
}
# Verify the original four fits before spending time on the subsets.
first <- lapply(c("early","adult"),run_fit)
write.table(do.call(rbind,lapply(first,function(r)r$check)),file.path(out,"full_refit.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
results <- parallel::mclapply(names(scenarios)[-(1:2)],run_fit,mc.cores=cores,mc.preschedule=FALSE)
stopifnot(all(vapply(results,function(o)is.list(o)&&is.data.frame(o$value),logical(1))))
tab <- do.call(rbind,lapply(c(first,results),function(r)r$value))
stopifnot(nrow(tab)==23L*12L,!anyDuplicated(tab[c("id","model","scope","criterion")]))
write.table(tab,file.path(out,"equal_n.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
for(label in c("adjusted","unadjusted")){
    q <- tab[tab$model==label,]
    print(q[q$id%in%c("early","adult"),])
    print(aggregate(n~scope+criterion,q[!q$id%in%c("early","adult"),],function(v)c(min=min(v),median=median(v),max=max(v))))
}
cat("All 46 refits, including all 21 choices of adult pairs, checked\n")
