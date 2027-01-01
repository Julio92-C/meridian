# 00_setup.R — load libraries, resolve paths, helper utilities.
# Sourced first by run_pipeline.R; all other R/ modules assume these are loaded.

# The release version: the one place it is set (manifest.json, NEWS.md and the
# README badge must agree; tests/testthat/test-manifest.R checks NEWS.md).
MERIDIAN_VERSION <- "1.4.1"

suppressPackageStartupMessages({
  library(yaml)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(ggplot2)
  library(ggpubr)
  library(paletteer)
})

#' Resolve a path relative to the project_root defined in the config.
resolve_path <- function(cfg, key) {
  path <- cfg$inputs[[key]]
  if (is.null(path)) path <- cfg$outputs[[key]]
  file.path(cfg$project_root, path)
}

#' Read the study metadata (cfg$metadata$file). The sample ID, group and
#' random-effect columns are read as text, never type-guessed: IDs such as
#' "001" or "1e5" and levels such as "01" must match the sample names in the
#' input tables exactly. Other columns are guessed as before (numeric
#' covariates stay numeric). Every stage reads the metadata through this.
read_metadata <- function(cfg, path = file.path(cfg$project_root, cfg$metadata$file)) {
  text_cols <- unique(as.character(unlist(c(cfg$metadata$sample_id_col, cfg$metadata$group_cols,
                                            cfg$metadata$random_effect))))
  ct <- do.call(readr::cols, c(stats::setNames(rep(list(readr::col_character()), length(text_cols)), text_cols),
                               list(.default = readr::col_guess())))
  readr::read_csv(path, col_types = ct, show_col_types = FALSE, progress = FALSE)
}

#' Formula `response ~ group` (or `~ group`) for a metadata column name, which
#' may be non-syntactic ("Age band", "Immunodeficiency-diagnosis"): the name
#' is backquoted, so it parses and finds the column. `env` is the caller's frame,
#' as reformulate() would use, so a response such as a local distance object
#' (adonis2's `d`) resolves there.
group_formula <- function(group, response = NULL, env = parent.frame()) {
  stats::reformulate(sprintf("`%s`", gsub("`", "", group, fixed = TRUE)),
                     response = response, env = env)
}

#' Log a step to both stdout and the run log file.
pipeline_log <- function(cfg, msg) {
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  line  <- sprintf("[%s] %s", stamp, msg)
  message(line)
  log_path <- file.path(cfg$project_root, cfg$outputs$log_file)
  dir.create(dirname(log_path), recursive = TRUE, showWarnings = FALSE)
  cat(line, "\n", file = log_path, append = TRUE)
}

#' Path of the per-run stage error table (next to the run log). Written by
#' run_pipeline.R's stage safety net; read by R/14 and the report banner.
stage_errors_file <- function(cfg) {
  file.path(cfg$project_root, dirname(cfg$outputs$log_file), "stage_errors.csv")
}

#' Stage errors recorded in this run as a data.frame(stage, error); 0 rows if none.
read_stage_errors <- function(cfg) {
  path <- stage_errors_file(cfg)
  if (!file.exists(path)) {
    return(data.frame(stage = character(0), error = character(0)))
  }
  utils::read.csv(path, stringsAsFactors = FALSE)
}

#' Stage dependency map: stages that consume another stage's on-disk output.
#' resistome / virulome / mobilome / network all read genetable_normdata.csv
#' (ge_load_norm_table), so a failed normalisation would otherwise let them
#' silently use a previous run's table.
.STAGE_UPSTREAM <- list(
  resistome = "normalisation",
  virulome  = "normalisation",
  mobilome  = "normalisation",
  network   = "normalisation",
  daa_tree  = "differential_abundance"
)

#' Names of the upstream stages of `name` that are in `failed` (character vector
#' of failed stage names, or a stage_errors data.frame). character(0) if none.
upstream_failed <- function(name, failed, deps = .STAGE_UPSTREAM) {
  if (is.data.frame(failed)) failed <- failed$stage
  intersect(deps[[name]] %||% character(0), failed)
}

#' Read and validate the study config.
load_config <- function(path) {
  cfg <- yaml::read_yaml(path)
  # Runtime override: MERIDIAN_PROJECT_ROOT wins over the config's host path,
  # so the SAME config.yaml runs unchanged natively and in-container. With the
  # env var unset, native behaviour is identical (backward-compatible).
  env_root <- Sys.getenv("MERIDIAN_PROJECT_ROOT", unset = "")
  if (nzchar(env_root)) cfg$project_root <- env_root
  stopifnot(
    !is.null(cfg$project_root),
    dir.exists(cfg$project_root),
    !is.null(cfg$metadata$file),
    !is.null(cfg$metadata$sample_id_col)
  )
  # Which figures this run writes (figures.set: core | full; R/utils_figures.R).
  if (exists("set_figure_set", mode = "function")) set_figure_set(cfg)
  cfg
}

# Allowed values for cfg$stats$padjust_method. Matches `stats::p.adjust`
# methods plus "none" (no correction). BH is the field standard for
# omics-style multiple testing; BY is the more conservative variant for
# arbitrary-dependence FDR control.
PADJUST_METHODS_ALLOWED <- c(
  "BH", "fdr",            # Benjamini-Hochberg (PRDS dependence)
  "BY",                   # Benjamini-Yekutieli (arbitrary dependence)
  "bonferroni",           # FWER, most conservative
  "holm", "hochberg",     # FWER step-down / step-up
  "hommel",
  "none"                  # explicit opt-out
)

#' Resolve the configured p-value adjustment method. Defaults to "BH" when
#' unset so legacy configs continue to behave the same. Errors fast on an
#' unknown method name to avoid silent typos.
padjust_method <- function(cfg) {
  m <- cfg$stats$padjust_method %||% "BH"
  if (!m %in% PADJUST_METHODS_ALLOWED) {
    stop(sprintf(
      "cfg$stats$padjust_method = '%s' is not allowed (choose: %s)",
      m, paste(PADJUST_METHODS_ALLOWED, collapse = ", ")
    ))
  }
  m
}

#' Convenience wrapper: adjust a vector of raw p-values using the
#' configured method. NA-tolerant. Use this at every call site instead of
#' a bare `stats::p.adjust(p, method = "BH")` so the cfg knob actually
#' threads through.
padjust_p <- function(p, cfg) {
  m <- padjust_method(cfg)
  if (m == "none") return(p)
  stats::p.adjust(p, method = m)
}

#' Cross-module stats accumulator for families that span more than one
#' R/ module (e.g. resistome / virulome / mobilome each run their own
#' alpha-diversity KW per metric). Each module appends a row with
#' `padj_summary_record`; a finaliser reads the accumulated CSV, groups by
#' `family`, family-adjusts within each group with the configured method,
#' and writes a `<datasets>/stats/<surface>_padj_summary.csv`.
.padj_summary_path <- function(cfg, surface) {
  file.path(cfg$project_root, cfg$outputs$datasets_dir, "stats",
            sprintf("%s_raw.csv", surface))
}

#' Clear any prior accumulator for `surface`, and the summary a previous
#' run finalised from it. Call once at the top of a run (run_pipeline.R does
#' this) so re-runs neither append to stale rows nor report the previous run's
#' summary when this run does not finalise one (#18).
padj_summary_reset <- function(cfg, surface) {
  p <- .padj_summary_path(cfg, surface)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  summary <- sub("_raw\\.csv$", "_padj_summary.csv", p)
  for (f in c(p, summary)) if (file.exists(f)) file.remove(f)
  invisible(p)
}

#' Append one (surface, family, key, raw_p) row to the accumulator. Safe
#' to call repeatedly; creates the CSV with a header on first call.
padj_summary_record <- function(cfg, surface, family, key, raw_p) {
  p <- .padj_summary_path(cfg, surface)
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  row <- data.frame(family = as.character(family),
                    key    = as.character(key),
                    raw_p  = as.numeric(raw_p),
                    stringsAsFactors = FALSE)
  if (!file.exists(p)) {
    utils::write.table(row, p, sep = ",", row.names = FALSE,
                       col.names = TRUE)
  } else {
    utils::write.table(row, p, sep = ",", row.names = FALSE,
                       col.names = FALSE, append = TRUE)
  }
  invisible(p)
}

#' Read the accumulator, family-adjust within each `family` group, write
#' a summary CSV. Returns the summary tibble (invisibly) so callers can
#' surface it directly if needed. No-op when the accumulator is missing
#' (e.g. surface wasn't exercised this run).
padj_summary_finalise <- function(cfg, surface) {
  in_path  <- .padj_summary_path(cfg, surface)
  if (!file.exists(in_path)) return(invisible(NULL))
  raw      <- utils::read.csv(in_path, stringsAsFactors = FALSE)
  if (nrow(raw) == 0) return(invisible(NULL))
  method   <- padjust_method(cfg)
  raw$p_adj <- NA_real_
  for (f in unique(raw$family)) {
    idx <- raw$family == f
    raw$p_adj[idx] <- padjust_p(raw$raw_p[idx], cfg)
  }
  raw$method <- method
  out_path <- sub("_raw\\.csv$", "_padj_summary.csv", in_path)
  readr::write_csv(raw, out_path)
  invisible(raw)
}

# `%||%` is needed by padjust_method but the rest of the pipeline only
# defines it inside individual modules. Define it here too so 00_setup is
# self-contained.
if (!exists("%||%")) {
  `%||%` <- function(a, b) if (is.null(a)) b else a
}
