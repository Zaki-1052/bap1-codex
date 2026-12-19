# investigations/polycomb/code/methyl_check_keys.R
# Why did a string join miss a few existing 25 kb coordinates?
pc <- Sys.getenv("PC")
k <- read.delim(file.path(pc,"results/methyl_keys_main.tsv"))
q <- read.delim(file.path(pc,"../contacts/results/rna_bin_logcpm.tsv.gz"))
x <- 25000*(k$center%/%25000)
s <- paste(k$chrom,x)
target <- paste(q$chrom,q$start)
bad <- is.na(match(s,target))
print(table(bad))
print(head(s[bad]))
i <- match(paste(k$chrom,as.integer(x)),paste(q$chrom,as.integer(q$start)))
print(table(is.na(i)))
stopifnot(!anyNA(i),all(k$chrom==q$chrom[i]),all(x==q$start[i]),all(k$center<q$end[i]))
print(head(data.frame(missed=s[bad],correct=target[i[bad]])))

