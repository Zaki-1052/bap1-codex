# reviews/audit_contacts/native.R
# Recover all 3x3 windows at the three native resolutions directly from Juicer observations.
suppressPackageStartupMessages({library(strawr);library(Rcpp);library(data.table)})
setDTthreads(1L)
a <- commandArgs(trailingOnly=TRUE)
age <- a[[1]]
out <- a[[2]]
stopifnot(age %in% c("adult","P13"))
print(sessionInfo())
sourceCpp("pixels.cpp",cacheDir=file.path(Sys.getenv("TMPDIR"),"compiled"))
lab <- Sys.getenv("LAB_RS","/data2/rs_256")
samples <- c(paste0("ctrl_M",1:3),paste0("mut_M",1:3))
files <- file.path(lab,"hic/GENOVA/hic",paste0(age,"_reps"),paste0(samples,".hic"))
print(file.info(files)[,c("size","mtime")])
readtable <- function(f) fread(cmd=paste("gzip -cd",shQuote(f)))
candidates <- readtable(file.path(out,paste0(age,"_candidates.tsv.gz")))
candidate_file <- file.path(out,paste0(age,"_candidates.tsv.gz"))
stopifnot(all(file.exists(files)),all(vapply(files,function(f)all(c(5000L,10000L,25000L)%in%readHicBpResolutions(f)),logical(1))))
for (file in files) print(readHicNormTypes(file))
cols <- c("chr1","start1","end1","chr2","start2","end2")
for(k in c(25L,10L,5L)) {
  step <- 1000L*k
  d <- candidates[resolution==step & chr1 %in% paste0("chr",1:19)]
  stopifnot(all(d$chr1==d$chr2),all(d$start2-d$start1>=2*step))
  saved <- file.path(out,sprintf("%s_%dkb_observed.tsv.gz",age,k))
  if(file.exists(saved))stop(saved," exists")
  original <- readtable(file.path(Sys.getenv("WORK"),"retained/contacts",sprintf("loops_%s_%dkb.tsv.gz",age,k)))
  index <- d[original, on=cols, which=TRUE]
  stopifnot(!anyNA(index),all(d$historical[index]),!anyDuplicated(index))
  for(i in seq_along(samples)) {
    sample <- samples[i]
    b <- numeric(nrow(d))
    for(ch in unique(d$chr1)){
      j <- which(d$chr1==ch)
      started <- proc.time()
      x <- straw("NONE",files[i],ch,ch,"BP",step,matrix="observed")
      stopifnot(nrow(x)>0)
      b[j] <- windows(x$x,x$y,x$counts,d$start1[j],d$start2[j],step,1L)
      if(i==1L && ch=="chr8"){
        # Direct scalar check of the accumulator.
        for(m in head(j,2L)){
          z <- abs(x$x-d$start1[m])<=step & abs(x$y-d$start2[m])<=step
          stopifnot(b[m]==sum(x$counts[z]))
        }
      }
      cat(age,k,sample,ch,length(j),sum(b[j]),(proc.time()-started)[3],"sec\n")
      rm(x)
      gc(verbose=FALSE)
    }
    stopifnot(all(is.finite(b)),all(b>=0),all(b==round(b)))
    delta <- b[index]-original[[sample]]
    cat("Validation",age,k,sample,length(delta),"differences",sum(delta!=0),"largest",max(abs(delta)),"\n")
    stopifnot(all(delta==0))
    d[[sample]] <- b
    z <- file.path(Sys.getenv("TMPDIR"),sprintf("%s_%dkb_%s_checkpoint.rds",age,k,sample))
    saveRDS(b,z)
  }
  fwrite(d,saved,sep="\t")
  print(saved)
}
cat("PASS\n")
