# research/investigations/ub_composition/lab_trace/code/diffbind_probe/dbdefaults2.R
# Run with /home/ubuntu/miniconda3/envs/diffbind/bin/Rscript (DiffBind 3.16.0); read-only probe of defaults.
suppressMessages(library(DiffBind))
f <- deparse(DiffBind:::pv.normalize)
i <- grep("normalize == PV_NORM_DEFAULT", f, fixed=TRUE)
print(i)
cat(f[max(1,i[1]-30):min(length(f),i[1]+30)], sep="\n")
