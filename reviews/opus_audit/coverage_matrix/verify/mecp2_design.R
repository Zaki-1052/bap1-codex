# research/reviews/opus_audit/coverage_matrix/verify/mecp2_design.R
# Reads the saved DiffBind objects of the P12 and P13 MeCP2-GST runs with base R (DiffBind is not
# installed; the DBA object is an S3 list) and prints the design formula, sample conditions,
# minOverlap-related fields and the normalization record. Read only.
cat(format(Sys.time(), tz = "UTC"), "UTC start\n")
for (f in c("/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P12_260528/diffbind_object.rds",
            "/data2/rs_256/workdir/DPA/MeCP2/MeCP2_P13/diffbind_meCP2_object.rds")) {
  o <- readRDS(f)
  cat("FILE", f, "class", paste(class(o), collapse = ","), "\n")
  cat("  top-level fields:", paste(head(names(o), 60), collapse = " "), "\n")
  if (!is.null(o$design)) cat("  design:", format(o$design), "\n")
  if (!is.null(o$contrasts)) for (i in seq_along(o$contrasts)) {
    ct <- o$contrasts[[i]]
    cat("  contrast", i, "fields:", paste(names(ct), collapse = " "), "\n")
    if (!is.null(ct$design)) cat("   contrast design:", format(ct$design), "\n")
    if (!is.null(ct$name1)) cat("   name1:", ct$name1, " name2:", ct$name2, "\n")
  }
  if (!is.null(o$class)) { cl <- o$class; rn <- rownames(cl); for (r in intersect(c("ID","Condition","Replicate","Treatment"), rn)) cat("  ", r, ":", paste(cl[r, ], collapse = ","), "\n") }
  if (!is.null(o$norm)) cat("  norm fields:", paste(names(o$norm), collapse = " "), "\n")
  if (!is.null(o$norm$DESeq2)) cat("  DESeq2 norm:", paste(names(o$norm$DESeq2), collapse=" "), " lib.method:", format(o$norm$DESeq2$lib.method), " norm.method:", format(o$norm$DESeq2$norm.method), "\n")
  if (!is.null(o$minOverlap)) cat("  minOverlap:", o$minOverlap, "\n")
  if (!is.null(o$config$design)) cat("  config$design:", format(o$config$design), "\n")
}
cat(format(Sys.time(), tz = "UTC"), "UTC done\n")
