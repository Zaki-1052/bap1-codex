# investigations/contacts/code/normalize_rna.R
# Summarize one library per animal. The coverage label here refers to RNA fragments,
# not an estimate of polymerase activity.
suppressPackageStartupMessages({library(data.table); library(edgeR)})
setDTthreads(1)
out <- file.path(Sys.getenv('CONTACTS'),'results')
base <- file.path(Sys.getenv('RESEARCH'),'investigations','rna','tables')
print(sessionInfo())
a <- fread(cmd=paste('gzip -dc',shQuote(file.path(out,'rna_bin_counts.tsv.gz'))))
clean <- fread(cmd=paste('gzip -dc',shQuote(file.path(out,'axis25_minimal.tsv.gz'))),select=c('chrom','start','end'))
labs <- fread(file.path(base,'adult_workbook_te_library_matches.tsv'))
lib <- c(paste0("RNAseqLateCtrl",1:7),paste0("RNAseqLateMut",1:7))
stopifnot(setequal(lib,labs$te_sample))
m <- labs[match(lib,te_sample)]
stopifnot(all(m$age_days[1:7]==m$age_days[8:14]),all(m$sex[1:7]==m$sex[8:14]))
ix <- a[clean,on=.(chrom,start,end),which=TRUE]
stopifnot(!anyNA(ix),length(unique(ix))==nrow(clean))
mat <- as.matrix(a[ix,..lib])
stopifnot(ncol(mat)==14,nrow(mat)==87797L,all(mat>=0), all(mat==round(mat)))
ed <- DGEList(mat,group=factor(m$condition,levels=c("ctrl","mut")))
ed <- calcNormFactors(ed,method="TMM")
s <- data.table(sample=lib,stage='adult',age_days=m$age_days,sex=m$sex,
                n_empty=colSums(mat==0),median=apply(mat,2,median),
                assigned_in_analysis=ed$samples$lib.size,TMM=ed$samples$norm.factors,
                effective=ed$samples$lib.size*ed$samples$norm.factors)
print(s)
fwrite(s,file.path(out,'rna_bin_libraries.tsv'),sep='\t')
u <- cpm(ed,log=TRUE,prior.count=2)
aggregate <- data.table(control=rowMeans(u[,1:7]),mutant=rowMeans(u[,8:14]),
    avg=rowMeans(u),difference=rowMeans(u[,8:14]-u[,1:7]),counts=rowSums(mat),
    variance=apply(u[,1:7],1,var)+apply(u[,8:14],1,var))
stopifnot(all(is.finite(as.matrix(aggregate))))
fwrite(cbind(clean,aggregate,as.data.table(u)),file.path(out,'rna_bin_logcpm.tsv.gz'),sep='\t')
