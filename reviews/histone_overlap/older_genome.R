# reviews/histone_overlap/older_genome.R
# Inspect saved class metadata from a possible older source, without evaluating archived analysis code.
suppressPackageStartupMessages({library(regioneR);library(regioneReloaded)})
print(sessionInfo())
p <- file.path(Sys.getenv("LAB_RS","/data2/rs_256"),"workdir/overlap/runs/260304_randomizeregions/epi_randomizeregions_results.RData")
e <- new.env(parent=emptyenv())
print(tools::md5sum(p)); print(load(p,envir=e))
for(key in ls(e)){
    obj <- e[[key]]
    print(key);print(class(obj))
    if(isS4(obj)&&'parameters'%in%slotNames(obj)){str(obj@parameters,max.level=2,vec.len=2,list.len=20)}
    else {str(obj,max.level=1,list.len=3,vec.len=2)}
}
