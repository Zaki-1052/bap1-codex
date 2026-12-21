# setup/verification/check_R_permissions.R
probe <- "/data2/codex/setup/verification/permission-fixture/original"
stopifnot(identical(readLines(probe), "Astra isolated permission test"))
attempt <- tryCatch(file(probe, open = "r+"), error = identity)
if (inherits(attempt, "connection")) {
    close(attempt)
    stop("Unexpected R write access to fixture")
}
print(attempt)
warnings()
# Require the operator to inspect the OS warning, since R's top-level error can be generic.
cat("Check the warning for permission denied or read-only file system.\n")
