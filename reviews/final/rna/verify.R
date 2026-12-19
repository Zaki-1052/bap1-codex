# reviews/final/rna/verify.R
# Validate the shared response with separate arithmetic, and check interaction directions.
src <- file.path(Sys.getenv("RESEARCH"),"investigations/rna/tables")
dest <- file.path(Sys.getenv("RESEARCH"),"reviews/final/rna")
tab <- function(stem,path=src)read.delim(file.path(path,paste0(stem,".tsv")),check.names=FALSE,quote="",comment.char="")
md <- tab("public_rnaseq_biology")
rownames(md) <- md$accession
early <- tab("salmon_p12_all_import_adjusted_normalized_counts")
adult <- tab("salmon_adult_adjusted_normalized_counts")
genes <- tab("common_counts",dest)$gene_id
stopifnot(length(genes)==10333,!anyDuplicated(genes))
get_y <- function(x) {
    ix <- match(genes,x$gene_id)
    stopifnot(!anyNA(ix))
    z <- as.matrix(x[ix,-1])
    stopifnot(min(z)>=0)
    log2(1+z)
}
y <- cbind(get_y(early),get_y(adult))
delta <- list()
for(age in c("p12","adult")){
    group <- md[md$stage==age,]
    # Within stage, each sex and exact age corresponds to one birth and collection in these data.
    v <- split(group,interaction(group$sex,group$age_days,drop=TRUE))
    z <- lapply(v,function(p) {
         stopifnot(length(unique(p$birth_date))==1L,length(unique(p$collection_date))==1L)
         if(length(unique(p$condition))<2L)return(NULL)
         rowMeans(y[,p$accession[p$condition=="mut"],drop=FALSE])-rowMeans(y[,p$accession[p$condition=="ctrl"],drop=FALSE])
    })
    delta[[age]] <- do.call(cbind,z)
}
stopifnot(ncol(delta$p12)==3L,ncol(delta$adult)==5L)
mean_cross <- function(x) {
   a <- crossprod(x)/nrow(x)
   mean(a[upper.tri(a)])
}
scores <- c(p12_cross=mean_cross(delta$p12),adult_cross=mean_cross(delta$adult),
            shared=mean(crossprod(delta$p12,delta$adult))/nrow(y))
print(scores)
v <- tab("cross_products",dest)
old <- subset(v,source=="DESeq"&scale=="raw"&panel=="genes50")
stopifnot(max(abs(scores-old$mean[match(names(scores),old$metric)]))<1.e-10)
x <- tab("equal_n",dest)
count <- function(key,h,a) {
    z <- subset(x,scope==key&criterion==h & model==a)
    s <- z$n[z$id=="early"];u <- z$n[z$id=="adult"]
    b <- z$n[!(z$id%in%c("adult","early"))]
    stopifnot(length(b)==21L,all(z$up+z$down==z$n),all(z$denominator>=z$valid_q))
    data.frame(family=key,cut=h,model=a,early=s,adult=u,minimum=min(b),median=median(b),
                     maximum=max(b),adult_bigger=sum(b>s),same=sum(b==s),smaller=sum(b<s))
}
pars <- unique(x[,c("scope","criterion","model")])
n <- do.call(rbind,lapply(seq_len(nrow(pars)),function(i)count(pars$scope[i],pars$criterion[i],pars$model[i])))
print(n)
write.table(n,file.path(dest,"call_summary.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
# Genes passing the direct interaction test in the original joint fit. The
# component signs are additional descriptions after this outcome selection.
output <- list()
for (m in c("adjusted","unadjusted")){
    load_fit <- function(s)tab(paste("salmon_joint",m,s,sep="_"))
    test <- load_fit("genotype_age_interaction")
    a <- load_fit("adult_genotype")
    e <- load_fit("early_genotype")
    stopifnot(identical(test$gene_id,a$gene_id),identical(test$gene_id,e$gene_id))
    ok <- is.finite(test$log2FoldChange)
    stopifnot(max(abs((a$log2FoldChange-e$log2FoldChange-test$log2FoldChange)[ok]))<1.e-8)
    for (which in c("all","common")) {
        take <- if(which=="common")test$gene_id%in%genes else test$in_model
        retain <- take & is.finite(test$padj) & test$padj<.05
        early <- e$log2FoldChange[retain]
        late <- a$log2FoldChange[retain]
        output[[length(output)+1]] <- data.frame(model=m,scope=which,n=sum(take),
          tested=sum(take&is.finite(test$padj)),called=sum(retain),larger_in_adult=sum(abs(late)>abs(early)),
          larger_in_early=sum(abs(late)<abs(early)),opposite=sum(early*late<0))
    }
}
o <- do.call(rbind,output)
print(o)
write.table(o,file.path(dest,"interactions.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(sessionInfo())
