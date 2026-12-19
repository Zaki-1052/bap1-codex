# investigations/em_strands/coverage.R
# Check shared strands, omission of a pool and raw depth distribution.
home <- file.path(Sys.getenv("RESEARCH"), "investigations/em_strands")
path <- file.path(home,"input/cg_strands.zip")
names <- unzip(path,list=TRUE)$Name
files <- names[endsWith(names,".bin")]
stopifnot(length(files)==8L)
depth <- vapply(files, function(f) {
    h <- unz(path,f,open="rb")
    raw <- readBin(h,"raw",n=211420L*12L+1L)
    close(h)
    stopifnot(length(raw)==211420L*12L)
    bytes <- matrix(as.integer(raw),6L)
    stopifnot(all(bytes[3:4,]==0L))
    bytes[1,]+256L*bytes[2,]
},integer(422840L))
d <- pmin(depth[seq(1,422840L,by=2),],depth[seq(2,422840L,by=2),])
support <- do.call(rbind,lapply(c(1L,3L,5L,10L),function(minimum) {
   present <- d>=minimum
   data.frame(minimum=minimum,sample=c(files,"all"),
              paired=c(colSums(present),sum(rowSums(present)==8L)),
              all_others=c(sapply(seq_len(8L),function(j)sum(rowSums(present[,-j])==7L)),NA))
}))
report <- read.delim(file.path(home,"results/export.tsv"))
stopifnot(all(support$paired[1:8]==report$panel_paired[match(sub(".bin$","",files),report$sample)]))
print(support)
stopifnot(support$paired[9L]==208320L,support$paired[18L]==193317L)
write.table(support,file.path(home,"results/R_depth.tsv"),row.names=FALSE,sep="\t",quote=FALSE)
