# setup/environments/inventory.R
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(1L, 2L))
out <- normalizePath(args[[1]], mustWork = TRUE)
verify <- length(args) == 2L
prefix <- normalizePath(Sys.getenv("CONDA_PREFIX"), mustWork = TRUE)
inside <- function(path) startsWith(normalizePath(path), paste0(prefix, "/"))
stopifnot(inside(R.home()))

libs <- .libPaths()
writeLines(libs, file.path(out, "R-libraries.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "R-startup.txt"))
packages <- installed.packages(lib.loc = libs, noCache = TRUE,
                               fields = c("Repository", "RemoteType", "RemoteSha"))
write_table <- function(x, name) {
    write.table(x, file.path(out, name), quote = FALSE, row.names = FALSE, sep = "\t")
}
write_table(packages, "R-packages.tsv")

# Imports in loops/scripts/{aggregate,extract_counts,edgeR}.R
required <- c("optparse", "mariner", "InteractionSet", "HDF5Array", "DelayedArray",
              "Matrix", "edgeR", "yaml", "strawr", "GenomicRanges",
              "ggplot2", "dplyr", "tibble", "svglite")
missing <- setdiff(required, packages[, "Package"])
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
for (name in required) {
    message("Loading ", name)
    library(name, character.only = TRUE)
}
writeLines(capture.output(sessionInfo()), file.path(out, "R-session.txt"))
# Collect the loaded namespaces and declared runtime dependencies.
selected <- packages[!duplicated(packages[, "Package"]), , drop = FALSE]
rownames(selected) <- selected[, "Package"]
deps <- tools::package_dependencies(required, db = selected, recursive = TRUE)
used <- sort(unique(c(required, loadedNamespaces(), unlist(deps, use.names = FALSE))))
used <- setdiff(used, "base")
paths <- vapply(used, function(p) normalizePath(find.package(p), mustWork = TRUE),
                character(1))
versions <- vapply(used, function(p) as.character(packageVersion(p)), character(1))
active <- data.frame(Package = used, Version = versions, Path = paths,
                     External = !inside(paths), row.names = NULL)
write_table(active, "R-active.tsv")
print(active[active$Package %in% required | active$External, ], row.names = FALSE)
if (verify) {
    original <- read.delim(file.path(args[[2]], "R-active.tsv"), colClasses = "character")
    found <- active$Version[match(original$Package, active$Package)]
    changed <- is.na(found) | original$Version != found
    if (any(changed)) {
        print(data.frame(package = original$Package[changed],
                         expected = original$Version[changed], actual = found[changed]))
        stop("R package set differs from SDSC")
    }
    if (any(active$External)) stop("An active R package resolves outside the private prefix")
    message("All recorded SDSC runtime R versions match")
}
