# Report hygiene: stage outputs from an earlier run must never look current, and
# a failed Quarto render must fail the report stage instead of shipping an old
# report. Nothing here needs Quarto: render_report() is pointed at a fake CLI.
source(file.path("..", "..", "R", "00_setup.R"))
source(file.path("..", "..", "R", "utils_stage_outputs.R"))
source(file.path("..", "..", "R", "10_virulome.R"))

new_cfg <- function(stages = list(), root = tempfile("meridian_stale_")) {
  dir.create(file.path(root, "Reports"), recursive = TRUE)
  list(project_root = root,
       outputs = list(datasets_dir = "Datasets", figures_dir = "Figures",
                      log_file = "Reports/pipeline.log",
                      report_html = "Reports/report.html"),
       stages = stages)
}
touch <- function(...) {
  p <- file.path(...)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  writeLines("x", p); p
}

test_that("enabled_stages mirrors the runner defaults", {
  expect_equal(enabled_stages(list(stages = list())),
               c("load_inputs", "shared_fraction", "taxa_tree", "panels", "manifest"))
  # daa_tree needs differential_abundance; a stage set to false is dropped
  on <- enabled_stages(list(stages = list(differential_abundance = TRUE,
                                          taxa_tree = FALSE, report = TRUE)))
  expect_true(all(c("differential_abundance", "daa_tree", "report") %in% on))
  expect_false("taxa_tree" %in% on)
  expect_false("daa_tree" %in% enabled_stages(list(stages = list(daa_tree = TRUE))))
})

test_that("clear_stage_outputs removes only the stage's own folders", {
  cfg <- new_cfg(list(resistome = TRUE))
  r <- cfg$project_root
  stale_ds  <- touch(r, "Datasets", "resistome", "old_group.csv")
  stale_fig <- touch(r, "Figures", "resistome", "old_group.png")
  other     <- touch(r, "Datasets", "virulome", "keep.csv")
  root_file <- touch(r, "Datasets", "genetable_normdata.csv")
  user_file <- touch(r, "my_notes", "resistome", "keep.txt")
  clear_stage_outputs(cfg, "resistome")
  expect_false(file.exists(stale_ds)); expect_false(file.exists(stale_fig))
  expect_false(dir.exists(file.path(r, "Datasets", "resistome")))
  for (f in c(other, root_file, user_file)) expect_true(file.exists(f))
  # no entry for a stage -> nothing happens (load_inputs, panels, report ...)
  expect_length(clear_stage_outputs(cfg, "panels"), 0)
  expect_true(file.exists(other))
})

test_that("differential_abundance clears aldex2 (dataset folder name differs)", {
  cfg <- new_cfg(list(differential_abundance = TRUE))
  f <- touch(cfg$project_root, "Datasets", "aldex2", "taxa", "a_vs_b.tsv")
  clear_stage_outputs(cfg, "differential_abundance")
  expect_false(file.exists(f))
})

test_that("clear_stage_outputs does not follow a datasets_dir that leaves the project", {
  cfg <- new_cfg(list(resistome = TRUE))
  outside <- touch(dirname(cfg$project_root), "meridian_outside_probe", "resistome", "f.csv")
  on.exit(unlink(dirname(dirname(outside)), recursive = TRUE), add = TRUE)
  cfg$outputs$datasets_dir <- file.path("..", "meridian_outside_probe")
  clear_stage_outputs(cfg, "resistome")
  expect_true(file.exists(outside))
})

test_that("stage_ran is FALSE for disabled and for failed stages", {
  cfg <- new_cfg(list(resistome = TRUE, mobilome = FALSE))
  expect_true(stage_ran(cfg, "resistome"))
  expect_false(stage_ran(cfg, "mobilome"))
  utils::write.table(data.frame(stage = "resistome", error = "boom"),
                     stage_errors_file(cfg), sep = ",", row.names = FALSE)
  expect_false(stage_ran(cfg, "resistome"))
})

test_that("virulome only reads the resistome table when resistome ran", {
  cfg <- new_cfg(list(virulome = TRUE))
  touch(cfg$project_root, "Datasets", "resistome", "drug_class_per_sample_TPM.csv")
  expect_false(stage_ran(cfg, "resistome"))     # file on disk, stage not run
  expect_true(grepl('stage_ran(cfg, "resistome")',
                    paste(deparse(run_virulome), collapse = " "), fixed = TRUE))
})

# ---- render_report ----------------------------------------------------------

# A stand-in for the Quarto CLI: `mode` is "fail" (exit 1), "nothing" (exit 0,
# no output) or "ok" (writes report.html next to the .qmd, like quarto does).
fake_quarto <- function(mode) {
  dir <- tempfile("fakeq_"); dir.create(dir)
  if (.Platform$OS.type == "windows") {
    p <- file.path(dir, "quarto.bat")
    body <- switch(mode, fail = "@exit /b 1", nothing = "@exit /b 0",
                   ok = c("@echo off", "echo hi> \"%~dp2report.html\"", "exit /b 0"))
  } else {
    p <- file.path(dir, "quarto")
    body <- switch(mode, fail = c("#!/bin/sh", "exit 1"), nothing = c("#!/bin/sh", "exit 0"),
                   ok = c("#!/bin/sh", "echo hi > \"$(dirname \"$2\")/report.html\"", "exit 0"))
    }
  writeLines(body, p)
  if (.Platform$OS.type != "windows") Sys.chmod(p, "755")
  p
}
fake_repo <- function() {
  repo <- tempfile("fakerepo_"); dir.create(file.path(repo, "templates"), recursive = TRUE)
  writeLines("---\ntitle: x\n---", file.path(repo, "templates", "report.qmd"))
  repo
}

test_that("a failing quarto render errors and removes the stale report", {
  cfg  <- new_cfg(); repo <- fake_repo()
  cfgf <- touch(cfg$project_root, "config.yaml")
  stale <- touch(cfg$project_root, "Reports", "report.html")
  expect_error(render_report(cfg, cfgf, repo, quarto = fake_quarto("fail")),
               "exit status")
  expect_false(file.exists(stale))
  # the same error becomes a stage error row via the runner's safety net
  e <- tryCatch(render_report(cfg, cfgf, repo, quarto = fake_quarto("fail")),
                error = function(e) e)
  utils::write.table(data.frame(stage = "report", error = conditionMessage(e)),
                     stage_errors_file(cfg), sep = ",", row.names = FALSE)
  expect_equal(read_stage_errors(cfg)$stage, "report")
})

test_that("exit 0 without an output is an error too", {
  cfg <- new_cfg(); repo <- fake_repo(); cfgf <- touch(cfg$project_root, "config.yaml")
  expect_error(render_report(cfg, cfgf, repo, quarto = fake_quarto("nothing")),
               "no report.html")
})

test_that("a successful render copies the report; the source templates stay untouched", {
  cfg <- new_cfg(); repo <- fake_repo(); cfgf <- touch(cfg$project_root, "config.yaml")
  out <- render_report(cfg, cfgf, repo, quarto = fake_quarto("ok"))
  expect_true(file.exists(file.path(cfg$project_root, "Reports", "report.html")))
  expect_equal(sort(list.files(file.path(repo, "templates"))), "report.qmd")
  expect_equal(Sys.getenv("MERIDIAN_REPO_ROOT", unset = "unset"), "unset")
})

test_that("without quarto the stage is a skip and no stale report remains", {
  cfg <- new_cfg(); repo <- fake_repo(); cfgf <- touch(cfg$project_root, "config.yaml")
  stale <- touch(cfg$project_root, "Reports", "report.html")
  expect_null(render_report(cfg, cfgf, repo, quarto = ""))
  expect_false(file.exists(stale))
})
