# manifest.json provenance (#15): the `pipeline` block must say which MERIDIAN
# release produced a run, also inside the container (no .git there), and the
# release version must be the same in R/00_setup.R, NEWS.md and the README.
# Sourced into this file's environment: sourcing into the global one would
# replace a pipeline_log stub that later test files rely on.
source(file.path("..", "..", "R", "00_setup.R"), local = TRUE)
source(file.path("..", "..", "R", "14_manifest.R"), local = TRUE)
source(file.path("..", "..", "R", "utils_stage_outputs.R"), local = TRUE)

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

# #24: the panels entry reads each composite's `subsection` from
# templates/frontiers_v2_slots.yaml. The repo root must come from the runner,
# not from the working directory or the script path.
panels_fixture <- function() {
  repo <- tempfile("meridian_repo_")
  dir.create(file.path(repo, "templates"), recursive = TRUE)
  writeLines(c("main:", "  fig1_overview:", "    subsection: community_overview"),
             file.path(repo, "templates", "frontiers_v2_slots.yaml"))
  proj <- tempfile("meridian_proj_")
  dir.create(file.path(proj, "Figures", "panels", "main"), recursive = TRUE)
  file.create(file.path(proj, "Figures", "panels", "main", "fig1_overview.png"))
  cfg <- list(
    project_root = proj,
    stages  = list(panels = TRUE),
    metadata = list(file = "metadata.csv", sample_id_col = "sample", group_cols = list("group")),
    outputs = list(datasets_dir = "Datasets", figures_dir = "Figures",
                   log_file = "Logs/pipeline.log")
  )
  list(repo = repo, cfg = cfg)
}

test_that("panels entry takes the slots YAML from the repo root it is given", {
  fx <- panels_fixture()
  withr::local_dir(tempdir())   # not the repo root
  entry <- build_stage_panels(fx$cfg, list(panels = 1), repo_root = fx$repo)
  expect_length(entry$figures, 1L)
  expect_identical(entry$figures[[1]]$subsection, "community_overview")
})

test_that("build_stages_index passes the repo root on to the panels entry", {
  fx <- panels_fixture()
  withr::local_dir(tempdir())
  idx <- build_stages_index(fx$cfg, list(panels = 1), repo_root = fx$repo)
  expect_identical(idx$panels$figures[[1]]$subsection, "community_overview")
})
