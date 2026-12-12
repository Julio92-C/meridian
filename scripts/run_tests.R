# Run the testthat suite locally (the same call CI makes inside the container).
#
# Usage, from the repository root:
#   Rscript scripts/run_tests.R              # whole suite
#   Rscript scripts/run_tests.R golden       # only files whose name matches "golden"
#
# Needs testthat plus the pipeline's R packages (renv::restore() or the container
# image). Exits non-zero on any failure, so it can gate a commit or a CI step.

args   <- commandArgs(trailingOnly = TRUE)
filter <- if (length(args) >= 1) args[[1]] else NULL

if (!requireNamespace("testthat", quietly = TRUE)) {
  stop("testthat is not installed; run renv::install('testthat') or use the container image")
}
if (!dir.exists("tests/testthat")) stop("run this from the repository root")

testthat::test_dir("tests/testthat", filter = filter, stop_on_failure = TRUE)
