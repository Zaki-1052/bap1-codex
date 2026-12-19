# investigations/evoc_strands/check_timing.R
# Independent verification of the two-marginal and three-coordinate checks.
# The latter uses every measured site without any biochemical score.
home <- file.path(Sys.getenv("RESEARCH"),"investigations")
result <- file.path(home,"evoc_strands/results")
sources <- file.path(home,c("evoc_strands/input/evoc_strands.zip","em_strands/input/cg_strands.zip"))
grid <- read.delim(file.path(home,"em_strands/results/reference_labels.tsv.gz"))
yes <- toupper(grid$wide)=="TRUE" & grid$tail==1L
N <- nrow(grid)
stopifnot(N==211420L)
get_evo <- function(sample) {
    h <- unz(sources[1],paste0(sample,".bin"),open="rb")
    g <- readBin(h,what="integer",size=2L,n=N*10L,signed=FALSE,endian="little")
    close(h)
    stopifnot(length(g)==10L*N)
    f <- matrix(g,nrow=10L)
    n <- rbind(f[3,]+f[4,],f[8,]+f[9,])
    list(T=f[c(3L,8L),]/n,H=f[c(2L,7L),]/n,n=n)
}
get_em <- function(label) {
    h <- unz(sources[2],paste0(label,".bin"),open="rb")
    x <- readBin(h,what="raw",n=N*12L)
    close(h)
    a <- matrix(as.integer(x),nrow=6L)
    n <- drop(c(1,256,65536,16777216)%*%a[1:4,])
    rates <- a[5,]+256*a[6,]
    value <- floor(n*rates/10000+.5)
    stopifnot(max(abs(value*10000-n*rates)-n/2)<=0)
    list(n=matrix(n,nrow=2L),T=matrix(value/n,nrow=2L))
}
names1 <- read.delim(file.path(home,"acquisition/results/libraries.tsv"))$sample_id
names2 <- unique(read.delim(file.path(home,"cohorts/results/deep_EM_evoC.tsv"))$em_sample)
first <- setNames(lapply(names1,get_evo),names1)
second <- setNames(lapply(names2,get_em),names2)
ok <- function(a) do.call(pmin,lapply(a,function(y) pmin(y$n[1,],y$n[2,])))
eligible <- yes & (ok(first)>=2L) & (ok(second)>=1L)
previous <- read.delim(file.path(result,"timing_site_support.tsv"))
obs <- list()
for (i in 1:2) for(j in 1:2) for (sex in c("F","M")) {
    early <- if(i==1) (grid$total0+grid$total2)/2 else (grid$total1+grid$total3)/2
    late <- if(j==1) (grid$total8+grid$total10)/2 else (grid$total9+grid$total11)/2
    take <- which(eligible & late-early>=20)
    m <- first[[paste0("evoC-Bap1-mut-",sex,if(j==1) "-B2" else "")]]
    h <- first[[paste0("evoC-Bap1-ctrl-",sex,if(j==1) "-B2" else "")]]
    e <- first[[paste("evoC-Bap1-P12-ctrl",sex,3-i,sep="-")]]
    em <- second[[paste0("mut_",sex,3-j)]]
    mean_t <- function(a) colMeans(a$T[,take])
    difference <- function(v) v[1,take]-v[2,take]
    # Independent determinant with columns for the time path under a common
    # gap contraction. Evaluate mutant gaps against interpolated gaps.
    # The mutant mean enters linearly. Use the independent EM mean for it
    # and independently remove the same-read contributions analytically.
    terms <- function(mut_mean) {
        da <- mut_mean-mean_t(e)
        db <- mean_t(h)-mut_mean
        v <- function(tag) da*difference(h[[tag]])+db*difference(e[[tag]])
        difference(m$T)*v("H")-difference(m$H)*v("T")
    }
    baseline <- terms(mean_t(m))
    # cov(Tmean, G) = [cov(T+,G+) - cov(T-,G-)] / 2, where
    # G+ is either T+ or H+ contained within T+.
    overlap <- function(tag) {
        w <- m[[tag]]*(1-m$T)/(m$n-1)
        difference(w)/2
    }
    remove <- overlap("T")*(difference(h$H)-difference(e$H))-
              overlap("H")*(difference(h$T)-difference(e$T))
    for (mode in c("other","corrected","raw")) {
        r <- switch(mode,other=terms(mean_t(em)),corrected=baseline-remove,raw=baseline)
        estimate <- mean(r)*1.e6
        old <- previous[previous$group=="gain" & previous$method=="all" & previous$depth==2 &
              previous$mode==mode & previous$sex==sex & previous$screen==10L*i+j,]
        stopifnot(nrow(old)==1L, old$n==length(take), abs(old$delta-estimate)<1.e-7)
        obs[[length(obs)+1L]] <- data.frame(i=i,j=j,sex=sex,mode=mode,n=length(take),
            estimate=estimate,difference=estimate-old$delta)
    }
}
d <- do.call(rbind,obs)
print(d)
print(aggregate(estimate~mode,d,mean))
write.table(d,file.path(result,"timing_check.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(sessionInfo())
