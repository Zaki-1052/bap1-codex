# reviews/audit_contacts/compare_vc.R
# Test whether the surprising P13 residuals can arise from normalization alone at matching windows.
suppressPackageStartupMessages({library(strawr);library(Rcpp);library(data.table)})
setDTthreads(1L)
print(sessionInfo())
sourceCpp("pixels.cpp",cacheDir=file.path(Sys.getenv("TMPDIR"),"compiled"))
out <- commandArgs(trailingOnly=TRUE)[1]
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
samples <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
folder <- file.path(Sys.getenv("REPOS"),"mariner_hi-c/loops/outputs/250831-early_outputs")
rows <- list()
for(k in c(25,10,5)){
    step <- 1000L*k
    f <- file.path(out,sprintf("P13_%dkb_observed.tsv.gz",k))
    d <- fread(cmd=paste("gzip -cd",shQuote(f)))
    f <- file.path(folder,sprintf("res_%dkb/06_counts_matrix.rds",k))
    before <- readRDS(f)
    # Check the chromosome used in both count and allele-direction validation.
    z <- d[chr1=="chr8"]
    for(s in samples){
        path <- file.path(lab,"hic/GENOVA/hic/P13_reps",paste0(s,".hic"))
        stopifnot("VC" %in% readHicNormTypes(path))
        px <- straw("VC",path,"chr8","chr8","BP",step)
        stopifnot(nrow(px)>0,all(is.finite(px$counts)))
        new <- windows(px$x,px$y,px$counts,z$start1,z$start2,step,2L)
        previous <- before[z$old_id,s]
        diff <- abs(previous-new)
        rec <- data.table(sample=s,kb=k,n=length(new),max_error=max(diff),exact=sum(diff==0),
                          close=sum(diff<1e-5),rho=cor(previous,new,method="spearman"))
        rows[[length(rows)+1L]] <- rec
        print(rec)
        rm(px); gc()
    }
}
fwrite(rbindlist(rows),file.path(out,"vc_check.tsv"),sep="\t")
cat("PASS\n")
