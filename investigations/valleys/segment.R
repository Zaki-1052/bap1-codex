# investigations/valleys/segment.R
# Apply a fixed definition to the two independent control half-groups at each age.
suppressPackageStartupMessages({
    library(BSgenome.Mmusculus.UCSC.mm10)
    library(MethylSeekR)
    library(data.table)
})
setDTthreads(1L)
stopifnot(packageVersion("MethylSeekR")=="1.46.0")
base <- file.path(Sys.getenv("WORK"),"retained","valleys")
tab <- file.path(Sys.getenv("RESEARCH"),"investigations","valleys","results")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L,args[1] %in% c("check","all"))
chroms <- if(args[1]=="check") "chr19" else paste0("chr",1:19)
order <- c("P12_1","P12_2","adult_1","adult_2")
meta <- fread(file.path(tab,"controls.tsv"))
input_version <- tools::md5sum(file.path(tab,"controls.tsv"))
implementation <- tools::md5sum(file.path(tab,"..","segment.R"))
message("MethylSeekR mean cutoff 0.3 and 0.5, minCover=5, nCpG=7, smoothing=3")
print(sessionInfo())
pdf(NULL)
# The package generates a diagnostic plot even for pdfFilename=NULL. It is not an analysis input.
segment <- function(cname, raw, source, threshold) {
    sel <- which(meta$chrom==cname & meta$source==source)
    stopifnot(length(sel)==1L)
    prefix <- paste(cname,source,round(threshold*100),sep="_")
    path <- file.path(base,"segments",paste0(prefix,".tsv.gz"))
    id <- file.path(base,"segments",paste0(prefix,".rds"))
    if(file.exists(id)){
        x <- readRDS(id)
        stopifnot(x$md5==unname(tools::md5sum(path)),x$implementation==unname(implementation),
                  x$input==unname(input_version))
        return(x)
    }
    j <- match(source,order)
    total <- raw[,2*j]
    modified <- raw[,2*j+1]
    m <- GRanges(cname,IRanges(raw[,1]+1L,width=1),strand="*",T=total,M=modified,
                 seqlengths=seqlengths(Mmusculus)[cname])
    stopifnot(sum(total)==meta$total[sel],sum(modified)==meta$modified[sel],all(modified<=total),
              sum(total>=5)==meta$covered[sel],all(diff(start(m))>0L))
    g <- segmentUMRsLMRs(m=m,meth.cutoff=threshold,nCpG.cutoff=7L,PMDs=NA,pdfFilename=NULL,
                         num.cores=1L,myGenomeSeq=Mmusculus,seqLengths=seqlengths(Mmusculus)[cname],
                         nCpG.smoothing=3L,minCover=5L)
    stopifnot(length(g)>0L,isDisjoint(g),is.unsorted(start(g))==FALSE,
              all(mcols(g)$pmeth>=0 & mcols(g)$pmeth<=1),all(mcols(g)$nCG.segmentation>=7))
    # Independent prefix-sum checks on every interval. Input positions code the plus-strand C.
    p <- start(m)[total>=5]
    L <- findInterval(start(g)-1L,p)
    H <- findInterval(end(g),p)
    f <- function(z){
        v <- c(0,cumsum(as.numeric(z[total>=5])))
        v[H+1L]-v[L+1L]
    }
    stopifnot(all(H-L==mcols(g)$nCG.segmentation),all(f(total)==mcols(g)$T),
              all(f(modified)==mcols(g)$M))
    result <- data.table(chrom=cname,start=start(g)-1L,end=end(g),cg=mcols(g)$nCG,
                         n=H-L,N=mcols(g)$T,M=mcols(g)$M,pmeth=mcols(g)$pmeth,type=mcols(g)$type,
                         site_mean=f(ifelse(total>0,modified/total,0))/(H-L),
                         first=p[L+1L]-1L,last=p[H]-1L)
    fwrite(result,path,sep="\t",compress="gzip",nThread=1L)
    nvalley <- sum(result$end-result$start>=5000 & result$pmeth<=.15 & result$type=="UMR")
    x <- data.table(chrom=cname,source=source,cut=threshold,file=basename(path),n=nrow(result),
                    umrs=sum(result$type=="UMR"),nmethyl=sum(result$N),valleys=nvalley,
                    md5=unname(tools::md5sum(path)),implementation=unname(implementation),input=unname(input_version))
    saveRDS(x,paste0(id,".temp"))
    stopifnot(file.rename(paste0(id,".temp"),id))
    message(prefix," ",nrow(result)," low regions, ",nvalley," large deep UMRs")
    x
}
results <- list()
for (cname in chroms) {
    infile <- file.path(base,"controls",paste0(cname,".bin"))
    n <- unique(meta$reference[meta$chrom==cname])
    stopifnot(length(n)==1L,file.size(infile)==9*n*4)
    z <- system2("sha256sum",infile,stdout=TRUE)
    stopifnot(strsplit(z," +")[[1]][1]==unique(meta$sha256[meta$chrom==cname]))
    raw <- matrix(readBin(infile,"integer",n=n*9L,size=4L,endian="little"),nrow=n)
    for (s in order) for (t in c(.3,.5)) {
        results[[length(results)+1L]] <- segment(cname,raw,s,t)
    }
    gc()
}
dev.off()
q <- rbindlist(results)
print(q[,.(n=sum(n),umrs=sum(umrs),valleys=sum(valleys)),by=.(source,cut)])
fwrite(q,file.path(tab,paste0("segments_",args[1],".tsv")),sep="\t")
