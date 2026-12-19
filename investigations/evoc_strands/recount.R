# investigations/evoc_strands/recount.R
# Reuse the independent workbook and sequence extraction from em_strands/reproduce.R.
# Every FASTA position, secondary score and age selector is checked again here.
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

home <- file.path(Sys.getenv("RESEARCH"), "investigations/evoc_strands")
result <- file.path(home,"results")
path <- file.path(home,"input/evoc_strands.zip")
unpacked <- unzip(path,list=TRUE)
samples <- sub(".bin$","",unpacked$Name[unpacked$Name!="manifest.json"])
ids <- read.delim(file.path(Sys.getenv("RESEARCH"),"investigations/acquisition/results/libraries.tsv"))
stopifnot(length(samples)==16L,setequal(samples,ids$sample_id))
read_counts <- function(label) {
    h <- unz(path,paste0(label,".bin"),open="rb")
    raw <- readBin(h,what="integer",n=nrow(d)*10L,size=2L,signed=FALSE,endian="little")
    close(h)
    stopifnot(length(raw)==nrow(d)*10L)
    counts <- matrix(raw,nrow=10L)
    coverage <- rbind(counts[3,]+counts[4,],counts[8,]+counts[9,])
    stopifnot(all(counts[c(5L,10L),]>=coverage))
    outcome <- t(counts[c(3L,1L,2L),]/rep(coverage[1,],each=3L)-
                 counts[c(8L,6L,7L),]/rep(coverage[2,],each=3L))*100
    outcome <- cbind(outcome,outcome[,1L]-outcome[,2L]-outcome[,3L])
    colnames(outcome) <- c("T","M","H","untyped")
    list(minimum=pmin(coverage[1,],coverage[2,]),y=outcome)
}
a <- lapply(samples,read_counts)
names(a) <- samples
minimum <- do.call(pmin,lapply(a,function(k) k$minimum))
stopifnot(sum(minimum>0)==178376L,sum(minimum>=3)==107995L)
cat("Both strands and ages",sum(minimum>0),sum(minimum>=3),"\n")
fits <- list()
for (early in 1:2) for (adult in 1:2) {
    young <- if(early==1L) (d$total0+d$total2)/2 else (d$total1+d$total3)/2
    older <- if(adult==1L) (d$total8+d$total10)/2 else (d$total9+d$total11)/2
    tag <- 10L*early+adult
    for (sex in c("F","M")) for (genotype in c("ctrl","mut")) for (stage in c("P12","adult")) {
        id <- if(stage=="P12") paste("evoC-Bap1-P12",genotype,sex,3L-early,sep="-") else
                  paste0("evoC-Bap1-",genotype,"-",sex,if(adult==1L) "-B2" else "")
        stopifnot(id %in% names(a))
        x <- a[[id]]
        for (test in c("each1","all1","all3")) {
            mask <- if(test=="each1") x$minimum>=1 else if(test=="all1") minimum>=1 else minimum>=3
            chosen <- mask & d$wide & d$tail==1L & (older-young >=20)
            model <- lm.fit(design[chosen,],x$y[chosen,])
            stopifnot(model$rank==7L,all(is.finite(model$coefficients)))
            fits[[length(fits)+1L]] <- cbind(data.frame(sample=id,group="gain",rule=test,screen=tag,age=stage,
                 sex=sex,genotype=genotype,available=sum(chosen),field=colnames(x$y)),as.data.frame(t(model$coefficients)))
        }
    }
}
q <- do.call(rbind,fits)
write.table(q,file.path(result,"independent_fits.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
print(aggregate(A~age+genotype+rule+field,q,mean))
print(sessionInfo())
