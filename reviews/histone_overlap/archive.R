# reviews/histone_overlap/archive.R
# Read the R objects saved by the older candidate analyses and show the installed software behavior.
suppressPackageStartupMessages({library(regioneR);library(regioneReloaded)})
print(sessionInfo())
print(regioneR::numOverlaps)
print(get("randomizeFastWithNoOverlappingControl",envir=asNamespace("regioneR")))
dir <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs")
for (d in c("260623_K27ac_me3_K119ub_K4me3_ATAC","260924_Milo_H2AK119ub_crosswise","260928_Milo_H2AK119ub_crosswise")) {
  rds <- file.path(dir,d,paste0(d,"_permtest.rds"))
  print(tools::md5sum(rds))
  q <- readRDS(rds)
  print(class(q))
  print(names(q))
  if (isS4(q)) print(slotNames(q))
  str(q,max.level=2,list.len=12,vec.len=1)
  str(q@parameters,max.level=2,vec.len=3,list.len=20)
  print(head(q@multiOverlaps[[1]],n=3))
}
