# utils_stage_outputs.R — which stages a run executes, per-stage output
# hygiene, and the Quarto report render.
#
# Stale-output mechanism (one rule, applied everywhere):
#   1. run_stage() calls clear_stage_outputs() BEFORE a stage runs, so a stage
#      only ever leaves behind files written by the current run (old group
#      levels, old pairwise tables and figures of renamed variables vanish).
#   2. A stage that is not in enabled_stages(cfg) is not cleaned (a run that
#      re-renders only the report must keep its inputs) but is also not READ:
#      the report, the manifest and cross-stage readers (virulome <- resistome,
#      daa_tree <- shared_fraction) ask stage_ran() / enabled_stages() first.
# Only the stage-owned subdirectories listed in .STAGE_OUTPUT_DIRS are ever
# deleted; files directly under Datasets/ or Figures/ (genetable_*, alpha and
# beta CSVs, ...) are overwritten by their stage and never removed, and nothing
# outside <project_root>/<datasets_dir|figures_dir> is touched.

`%||%` <- function(a, b) if (is.null(a)) b else a

# Stage-owned output subdirectories, relative to cfg$outputs$datasets_dir /
# cfg$outputs$figures_dir. panels is deliberately absent: it rebuilds its
# composites from the other stages and also hosts user-edited label keys.
.STAGE_OUTPUT_DIRS <- list(
  taxonomy               = list(datasets = character(0),        figures = "taxonomy"),
  shared_fraction        = list(datasets = "shared_fraction",   figures = "shared_fraction"),
  taxa_tree              = list(datasets = "taxa_tree",         figures = "taxa_tree"),
  relative_abundance     = list(datasets = "relative_abundance", figures = "relative_abundance"),
  alpha_diversity        = list(datasets = character(0),        figures = "alpha_diversity"),
  beta_diversity         = list(datasets = character(0),        figures = "beta_diversity"),
  differential_abundance = list(datasets = "aldex2",            figures = "differential_abundance"),
  daa_tree               = list(datasets = "daa_tree",          figures = "daa_tree"),
  resistome              = list(datasets = "resistome",         figures = "resistome"),
  virulome               = list(datasets = "virulome",          figures = "virulome"),
  mobilome               = list(datasets = "mobilome",          figures = "mobilome"),
  network                = list(datasets = "network",           figures = "network")
)

#' Ordered names of the stages a run executes for `cfg` (single source of truth
#' for run_pipeline.R, the report and the manifest). Defaults mirror the runner:
#' shared_fraction, taxa_tree, panels and manifest are on unless set to false;
#' daa_tree additionally needs differential_abundance.
enabled_stages <- function(cfg) {
  on  <- function(name, default = FALSE) isTRUE(cfg$stages[[name]] %||% default)
  stages <- c(
    "load_inputs",
    if (on("clean_data"))             "clean_data",
    if (on("normalisation"))          "normalisation",
    if (on("taxonomy"))               "taxonomy",
    if (on("shared_fraction", TRUE))  "shared_fraction",
    if (on("taxa_tree", TRUE))        "taxa_tree",
    if (on("relative_abundance"))     "relative_abundance",
    if (on("alpha_diversity"))        "alpha_diversity",
    if (on("beta_diversity"))         "beta_diversity",
    if (on("differential_abundance")) "differential_abundance",
    if (on("daa_tree", TRUE) && on("differential_abundance")) "daa_tree",
    if (on("resistome"))              "resistome",
    if (on("virulome"))               "virulome",
    if (on("mobilome"))               "mobilome",
    if (on("network"))                "network",
    if (on("report"))                 "report",
    if (on("panels", TRUE))           "panels",
    if (on("manifest", TRUE))         "manifest"
  )
  stages
}

#' TRUE when `name`'s outputs on disk belong to the current run: the stage is
#' enabled and has not been recorded as failed in stage_errors.csv.
stage_ran <- function(cfg, name) {
  name %in% enabled_stages(cfg) && !(name %in% read_stage_errors(cfg)$stage)
}

#' Delete the stage-owned output subdirectories of `name` (see header).
#' Returns the removed paths invisibly. Refuses to delete anything that does
#' not resolve to a strict descendant of project_root.
clear_stage_outputs <- function(cfg, name) {
  spec <- .STAGE_OUTPUT_DIRS[[name]]
  if (is.null(spec)) return(invisible(character(0)))
  root <- normalizePath(cfg$project_root, winslash = "/", mustWork = FALSE)
  removed <- character(0)
  for (kind in c("datasets", "figures")) {
    base <- cfg$outputs[[paste0(kind, "_dir")]]
    if (is.null(base) || !nzchar(base)) next
    for (sub in spec[[kind]]) {
      p <- file.path(cfg$project_root, base, sub)
      if (!dir.exists(p)) next
      np <- normalizePath(p, winslash = "/", mustWork = FALSE)
      if (!startsWith(np, paste0(root, "/")) || np == root) next
      unlink(p, recursive = TRUE, force = TRUE)
      removed <- c(removed, p)
    }
  }
  invisible(removed)
}

#' Render templates/report.qmd to cfg$outputs$report_html with the Quarto CLI.
#'
#' The image is read-only, so Quarto renders a throw-away copy of templates/
#' under tempdir() instead of writing report.html and report_files/ next to the
#' source. The report finds the R/ modules through MERIDIAN_REPO_ROOT (the copy
#' is not inside the repo) and everything else it needs is absolute (config
#' path, project_root). Any report left from an earlier run is deleted first,
#' and a non-zero Quarto status or a missing output is an error so run_stage()
#' records a stage failure (and `strict` can trigger) instead of shipping a
#' stale file. Returns the report path, or NULL when Quarto / report.qmd is not
#' available (the stage is then a logged skip, as before).
render_report <- function(cfg, cfg_path, repo_root, quarto = Sys.which("quarto")) {
  tpl_src    <- file.path(repo_root, "templates")
  report_out <- file.path(cfg$project_root, cfg$outputs$report_html)
  dir.create(dirname(report_out), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(report_out)) unlink(report_out)
  if (!file.exists(file.path(tpl_src, "report.qmd")) || !nzchar(quarto)) {
    pipeline_log(cfg, "Quarto not found or report.qmd missing — skipping HTML")
    return(invisible(NULL))
  }
  pipeline_log(cfg, "Rendering Quarto HTML report")
  cfg_abs <- normalizePath(cfg_path, winslash = "/", mustWork = TRUE)

  work <- tempfile("meridian_report_")
  dir.create(work)
  on.exit(unlink(work, recursive = TRUE, force = TRUE), add = TRUE)
  file.copy(tpl_src, work, recursive = TRUE)
  tpl <- file.path(work, "templates")
  qmd <- file.path(tpl, "report.qmd")
  # A report.html copied along from a developer checkout must not be mistaken
  # for this render's output.
  unlink(c(file.path(tpl, "report.html"), file.path(tpl, "report_files")),
         recursive = TRUE, force = TRUE)

  old <- Sys.getenv("MERIDIAN_REPO_ROOT", unset = NA_character_)
  Sys.setenv(MERIDIAN_REPO_ROOT = normalizePath(repo_root, winslash = "/"))
  on.exit(if (is.na(old)) Sys.unsetenv("MERIDIAN_REPO_ROOT") else
            Sys.setenv(MERIDIAN_REPO_ROOT = old), add = TRUE)
  # Quarto runs in the temp copy, so a relative project_root (e.g. the
  # repo-relative "tests/fixtures/chicken_batch1") would no longer resolve:
  # hand the report this run's absolute project root via the override that
  # load_config() already honours.
  old_root <- Sys.getenv("MERIDIAN_PROJECT_ROOT", unset = NA_character_)
  Sys.setenv(MERIDIAN_PROJECT_ROOT = normalizePath(cfg$project_root, winslash = "/",
                                                   mustWork = TRUE))
  on.exit(if (is.na(old_root)) Sys.unsetenv("MERIDIAN_PROJECT_ROOT") else
            Sys.setenv(MERIDIAN_PROJECT_ROOT = old_root), add = TRUE)

  # Render in place (inside the temp copy) — passing --output-dir / --output on
  # Windows breaks Quarto's lookup of its own report_files/ support dir during
  # embed. Format (`dashboard`) is set in the .qmd YAML; don't pass --to here.
  # The command itself is quoted only when needed: a bare quoted .bat/.cmd shim
  # (Windows installs) is not found by system2, but a path with spaces must be.
  status <- system2(if (grepl("[[:space:]]", quarto)) shQuote(quarto) else quarto,
                    c("render", shQuote(qmd),
                      "-P", shQuote(paste0("config=", cfg_abs))))
  built <- file.path(tpl, "report.html")
  if (!identical(as.integer(status), 0L))
    stop(sprintf("quarto render failed with exit status %s", status), call. = FALSE)
  if (!file.exists(built))
    stop("quarto render exited 0 but produced no report.html", call. = FALSE)
  if (!file.copy(built, report_out, overwrite = TRUE))
    stop(sprintf("could not copy the rendered report to %s", report_out), call. = FALSE)
  invisible(report_out)
}
