# reviews/final/histone/fits.R
# Estimate the adult effect at every development peak with enough fragment support,
# without requiring detection as a peak by any adult genotype library.
suppressPackageStartupMessages(library(edgeR))
folder <- file.path(Sys.getenv("RESEARCH"), "reviews/final/histone")
counts <- read.delim(file.path(folder, "counts.tsv.gz"), check.names=FALSE)
samples <- read.delim(file.path(folder, "libraries.tsv"), check.names=FALSE)
stopifnot(nrow(counts)==80531L, nrow(samples)==18L, !anyDuplicated(samples$sample))
results <- norms <- list()
for (region_name in c("full","summit")) {
    sel <- counts$region == region_name
    meta <- samples[samples$reference=="lab",]
    meta$condition <- factor(meta$condition, c("control","mutant"))
    stopifnot(all(table(meta$condition, meta$collection_date)[1,]==table(meta$condition, meta$collection_date)[2,]))
    design <- model.matrix(~factor(collection_date)+condition, meta)
    stopifnot(qr(design)$rank == 5L, colnames(design)[5]=="conditionmutant", length(unique(meta$pair))==6L)
    rownames(design) <- meta$sample
    m <- as.matrix(counts[sel,meta$sample])
    rownames(m) <- counts$dev_id[sel]
    stopifnot(is.integer(m), all(m>=0), identical(colnames(m),rownames(design)))
    # Apply the same support rule for the two normalization schemes.
    # Pooled count threshold is independent of which column is mutant.
    keep <- rowSums(m) >= 24L
    print(table(group=counts$group[sel], kept=keep))
    for (norm in c("none", "TMM")) {
        cat(region_name, norm, "at", format(Sys.time()), "\n")
        d <- DGEList(m[keep,], lib.size=meta$unique)
        d <- calcNormFactors(d, method=norm)
        stopifnot(identical(rownames(d$samples),meta$sample),all(d$samples$lib.size==meta$unique))
        norm_table <- data.frame(region=region_name, method=norm, sample=meta$sample, gt=meta$condition,
                                n=meta$unique, factor=d$samples$norm.factors)
        print(norm_table)
        d <- estimateDisp(d,design,robust=TRUE)
        fit <- glmQLFit(d,design,robust=TRUE,legacy=FALSE)
        tab <- glmQLFTest(fit,coef="conditionmutant")$table
        stopifnot(identical(rownames(tab), rownames(m)[keep]), all(is.finite(as.matrix(tab))),
                  all(tab$PValue>=0 & tab$PValue<=1))
        e <- data.frame(region=region_name, method=norm, dev_id=counts$dev_id[sel], eligible=keep,
                        coefficient=NA_real_,p=NA_real_,q=NA_real_)
        e$coefficient[keep] <- tab$logFC
        e$p[keep] <- tab$PValue
        e$q[keep] <- p.adjust(tab$PValue,method="BH")
        stopifnot(all(sign(e$coefficient[keep])==sign(fit$coefficients[,5])))
        results[[length(results)+1L]] <- e
        norms[[length(norms)+1L]] <- norm_table
        g <- ifelse(!e$eligible,"low",ifelse(e$q<.05,ifelse(e$coefficient>0,"up","dn"),"unresolved"))
        print(table(dev=counts$group[sel],adult=g))
        cat("common dispersion",d$common.dispersion,"\n")
    }
}
con <- gzfile(file.path(folder,"tests.tsv.gz"),"wt")
write.table(do.call(rbind,results),con,sep="\t",row.names=FALSE,quote=FALSE)
close(con)
write.table(do.call(rbind,norms),file.path(folder,"norm.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
print(sessionInfo())
cat("PASS\n")
