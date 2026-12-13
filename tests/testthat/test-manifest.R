# manifest.json provenance (#15): the `pipeline` block must say which MERIDIAN
# release produced a run, also inside the container (no .git there), and the
# release version must be the same in R/00_setup.R, NEWS.md and the README.
# Sourced into this file's environment: sourcing into the global one would
# replace a pipeline_log stub that later test files rely on.
source(file.path("..", "..", "R", "00_setup.R"), local = TRUE)
source(file.path("..", "..", "R", "14_manifest.R"), local = TRUE)

test_that("pipeline block records the release version without a git checkout", {
  no_git <- tempfile("meridian_nogit_")
  dir.create(no_git)
  withr::local_envvar(MERIDIAN_IMAGE = NA)
  p <- manifest_pipeline_info(no_git, Sys.time(), Sys.time())
  expect_identical(p$name, "MERIDIAN")
  expect_identical(p$repo, "https://github.com/Julio92-C/meridian")
  expect_identical(p$version, MERIDIAN_VERSION)
  expect_true(is.na(p$commit))
  expect_true(is.na(p$image))
})

test_that("pipeline block records the image reference when the image sets it", {
  withr::local_envvar(MERIDIAN_IMAGE = "ghcr.io/julio92-c/meridian:9.9.9")
  p <- manifest_pipeline_info(NULL)
  expect_identical(p$image, "ghcr.io/julio92-c/meridian:9.9.9")
})

test_that("MERIDIAN_VERSION matches the newest NEWS.md entry and the README badge", {
  news <- readLines(file.path("..", "..", "NEWS.md"), warn = FALSE)
  first <- grep("^# MERIDIAN ", news, value = TRUE)[[1]]
  expect_identical(sub("^# MERIDIAN ", "", first), MERIDIAN_VERSION)
  readme <- paste(readLines(file.path("..", "..", "README.md"), warn = FALSE), collapse = "\n")
  expect_true(grepl(sprintf("badge/version-%s-", MERIDIAN_VERSION), readme, fixed = TRUE))
})
