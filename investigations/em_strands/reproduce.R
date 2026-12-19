# investigations/em_strands/reproduce.R
# Start with the workbooks and native sequence. Recreate the two primary
# coefficient changes from the bytes in the returned ZIP using base R QR.
library(readxl)
library(Rsamtools)

home <- file.path(Sys.getenv("RESEARCH"), "investigations/em_strands")
kit <- file.path(Sys.getenv("RESEARCH"), "investigations/direction/external_check")
root <- Sys.getenv("WORK")
result <- file.path(home, "results")
source_path <- file.path(root, "downloads", "sequence")
book <- function(name,sheet,region) {
    d <- read_xlsx(file.path(source_path, name), sheet=sheet, range=region,
                   col_names=FALSE, .name_repair="minimal")
    d[[1]] <- gsub(" ", "", d[[1]], fixed=TRUE)
    d
}
writer <- book("PMC7335073_41467_2020_17109_MOESM4_ESM.xlsx","Activity data","A5:E4100")
oxidase <- book("PMC8786823_42003_2022_3033_MOESM4_ESM.xlsx","Tabelle1","A5:E260")
maint <- book("PMC7381644_41467_2020_17531_MOESM4_ESM.xlsx","6c","A4:B259")
words <- writer[[1]]
stopifnot(length(unique(words))==4096L,identical(words,gsub(" ","",writer[[4]],fixed=TRUE)))
std <- function(x) (x-mean(x))/sqrt(mean((x-mean(x))^2))
score <- function(x) std(log(x))
inside <- substr(words,2L,7L)
ox <- (oxidase[[2]]/mean(oxidase[[2]])+oxidase[[4]]/mean(oxidase[[4]]))/2
cat1 <- c("<0.4","0.4-0.6","0.6-0.8","0.8-1",">1")
d1 <- match(maint[[2]],cat1)
z <- cbind(A=score(writer[[2]]), B=score(writer[[5]]),
           TM=score(ox[match(inside,oxidase[[1]])]), D1=std(d1[match(inside,maint[[1]])]))
rownames(z) <- words
reverse_word <- as.character(reverseComplement(DNAStringSet(words)))
X <- z-z[reverse_word,]
stopifnot(!anyNA(X),max(abs(X+X[reverse_word,]))<1e-10)
d <- read.delim(file.path(result,"reference_labels.tsv.gz"),check.names=FALSE)
stopifnot(all(as.character(d$wide) %in% c("True","False","TRUE","FALSE")))
d$wide <- toupper(as.character(d$wide))=="TRUE"
stopifnot(is.logical(d$wide),!anyNA(d$wide))
panel <- read.delim(file.path(kit,"sites.tsv.gz"))
stopifnot(identical(d$base,panel$base),identical(d$chrom,panel$chrom),nrow(d)==211420L)
# Independently extract the oriented 8-mers and 21 bp negative control.
fa <- FaFile(file.path(root,"reference_data/mm10.fa"))
stopifnot(file.exists(index(fa)))
open(fa)
real <- shifted <- rep(NA_character_,nrow(d))
for (chrom in unique(d$chrom)) {
    j <- which(d$chrom==chrom)
    p <- panel$base[j]
    ref <- scanFa(fa,GRanges(chrom,IRanges(min(p)-3L,max(p)+25L)))[[1]]
    bases <- p-min(p)+1L
    real[j] <- as.character(Views(ref,start=bases,width=8L))
    alternative <- as.character(Views(ref,start=bases+21L,width=8L))
    shifted[j] <- paste0(substr(alternative,1L,3L),"CG",substr(alternative,6L,8L))
}
close(fa)
stopifnot(all(real %in% words),all(shifted %in% words))
design <- cbind(1,X[real,],X[shifted,c("A","TM")])
colnames(design) <- c("constant","A","B","TM","D1","shift_A","shift_TM")
path <- file.path(home,"input/cg_strands.zip")
read_calls <- function(sample) {
    h <- unz(path,paste0(sample,".bin"),open="rb")
    raw <- matrix(as.integer(readBin(h,what="raw",n=nrow(d)*12L)),nrow=6L)
    close(h)
    # One uint32 depth and uint16 hundredths of percent per position.
    n <- c(1,256,65536,16777216) %*% raw[1:4,]
    reported <- raw[5,]+256*raw[6,]
    stopifnot(max(n)<10000)
    calls <- floor((n*reported+5000)/10000)
    stopifnot(all(abs(calls*10000-reported*n)*2<=n))
    list(n=matrix(n,2L),value=matrix(100*calls/n,2L))
}
fit_rows <- list()
for (genotype in c("ctrl","mut")) for (sex in c("M","F")) for (batch in c(1L,2L)) {
    label <- paste0(genotype,"_",sex,batch)
    x <- read_calls(label)
    y <- x$value[1,]-x$value[2,]
    for (suffix in c(1L,2L)) {
        early <- if(suffix==1L) (d$total0+d$total2)/2 else (d$total1+d$total3)/2
        adult <- if(batch==1L) (d$total9+d$total11)/2 else (d$total8+d$total10)/2
        shift <- adult-early
        for (pop in c("gain","loss","stable")) for (depth in c(1L,3L)) {
            target <- switch(pop,gain=d$tail==1L & shift>=20,loss=d$tail==1L & shift<= -20,
                             stable=d$background==1L & abs(shift)<=5)
            use <- target & d$wide & x$n[1,]>=depth & x$n[2,]>=depth
            mod <- lm.fit(design[use,],y[use])
            stopifnot(mod$rank==ncol(design))
            id <- length(fit_rows)+1L
            fit_rows[[id]] <- cbind(data.frame(sample=label,group=pop,coverage=paste0("each",depth),
                 screen=10L*suffix+3L-batch,measured=sum(use)),as.data.frame(t(mod$coefficients)))
        }
    }
}
recreated <- do.call(rbind,fit_rows)
write.table(recreated,file.path(result,"R_fits.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
ref <- read.delim(file.path(result,"pools.tsv.gz"))
ref <- ref[ref$response=="strand_T",]
keys <- c("sample","group","coverage","screen")
matched <- merge(recreated,ref,by=keys)
stopifnot(nrow(matched)==96L,all(matched$measured.x==matched$measured.y))
for (item in colnames(design)[-1L]) {
    error <- max(abs(matched[[paste0(item,".x")]]-matched[[paste0(item,".y")]]))
    print(c(item,error))
    stopifnot(error<1e-8)
}
print(aggregate(A~group+coverage+sample, data=recreated, FUN=mean))
print(sessionInfo())
