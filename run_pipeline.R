#!/usr/bin/env Rscript
# run_pipeline.R — master runner.
# Usage:
#   Rscript run_pipeline.R projects/chicken_batch1/config.yaml

`%||%` <- function(a, b) if (is.null(a)) b else a

# Plots that are not saved explicitly must not open R's default pdf device,
# which writes Rplots.pdf into the working directory: the container image is
# read-only (/opt/meridian). A null pdf device discards them instead.
options(device = function(...) grDevices::pdf(NULL))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript run_pipeline.R <config.yaml>")
cfg_path <- args[[1]]

ofile    <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
file_arg <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
script   <- ofile %||% (if (length(file_arg)) file_arg[[1]] else NULL)
repo_root <- if (!is.null(script)) dirname(normalizePath(script)) else getwd()

# Source every R/NN_*.R stage module in order, plus any R/utils_*.R helpers.
# Stage files sort numerically; helpers are sourced afterwards so they can
# rely on anything defined in 00_setup.R.
mods <- sort(list.files(file.path(repo_root, "R"),
                        pattern = "^\\d+_.*\\.R$",
                        full.names = TRUE))
utils <- sort(list.files(file.path(repo_root, "R"),
                         pattern = "^utils_.*\\.R$",
                         full.names = TRUE))
invisible(lapply(c(mods, utils), source))

cfg <- load_config(cfg_path)

# Allow project_root to be overridden from the environment so a single baked-in
# config can be pointed at a bind-mounted study directory (e.g. in a container:
# `-e MERIDIAN_PROJECT_ROOT=/data`). Unset/empty leaves the config value as-is.
env_root <- Sys.getenv("MERIDIAN_PROJECT_ROOT", unset = "")
if (nzchar(env_root)) cfg$project_root <- env_root

# Format a duration in seconds as a human-readable string.
# < 60s  -> "12.3s"
# < 1h   -> "3m 12s"
# >= 1h  -> "1h 23m 12s"
fmt_duration <- function(secs) {
  if (is.na(secs) || secs < 0) return(NA_character_)
  if (secs < 60) return(sprintf("%.1fs", secs))
  h <- as.integer(secs %/% 3600)
  m <- as.integer((secs %% 3600) %/% 60)
  s <- as.integer(round(secs %% 60))
  if (h > 0) sprintf("%dh %dm %ds", h, m, s) else sprintf("%dm %ds", m, s)
}

pipeline_start <- Sys.time()
pipeline_log(cfg, sprintf("Starting pipeline for study '%s'", cfg$study$id))

# Cross-module stats accumulators: clear at startup (with the previous run's
# summary) so re-runs don't append to stale rows. Each surface is filled by
# ge_alpha_kw / similar helpers and finalised by the panels stage (R/13,
# for the supplementary workbook) and again by R/14 for the manifest.
padj_summary_reset(cfg, "ge_alpha_kw")

# Build the ordered list of stages that will actually run, so we can show
# "[i/n  pct%] stage_name" progress in the log as each one starts/finishes.
# (enabled_stages() lives in R/utils_stage_outputs.R so the report and the
# manifest agree with the runner on what ran.)
enabled_names <- enabled_stages(cfg)
total_stages <- length(enabled_names)
stage_idx    <- 0L
# Accumulators for the per-stage breakdown printed at the end of the run.
# stage_times: numeric seconds keyed by stage name (consumed by R/14 as-is).
# stage_mem:   peak R-allocated MB per stage (run-log only; not yet in manifest).
stage_times  <- list()
stage_mem    <- list()
pipeline_log(cfg, sprintf("Plan: %d stage(s) — %s",
                          total_stages, paste(enabled_names, collapse = ", ")))

# Peak R-managed memory across a stage. Uses gc()'s max-used MB column
# (col 6 — same index peakRAM::peakRAM uses internally; the column name
# is "(Mb)" which is ambiguous, so positional access is the robust path).
# No extra dep needed. Caveat: only R-internal allocation is counted —
# stages that shell out to external processes (notably `report`, which
# spawns Quarto) will under-report peak resident set.
measure_stage <- function(fn) {
  gc(reset = TRUE, verbose = FALSE)
  value <- fn()
  g <- gc(verbose = FALSE)
  mem_mb <- sum(as.numeric(g[, 6]), na.rm = TRUE)
  list(value = value, mem_mb = mem_mb)
}

# Stage safety net: an error in an analysis stage is logged, appended to
# <reports>/stage_errors.csv (read by the report banner and R/14's
# stage_status) and the run moves on, so one failing figure on sparse data
# doesn't cost the whole report. load_inputs / clean_data stay fatal: every
# later stage depends on them. `stages: strict: true` exits non-zero at the
# end (after report + manifest) when any stage failed.
.FATAL_STAGES <- c("load_inputs", "clean_data")
stage_errors  <- list()
stage_errors_path <- stage_errors_file(cfg)
if (file.exists(stage_errors_path)) file.remove(stage_errors_path)

record_stage_error <- function(name, e) {
  msg <- gsub("[\r\n]+", " ", conditionMessage(e))
  stage_errors[[name]] <<- msg
  pipeline_log(cfg, sprintf("STAGE FAILED: %s — %s", name, msg))
  dir.create(dirname(stage_errors_path), recursive = TRUE, showWarnings = FALSE)
  first <- !file.exists(stage_errors_path)
  utils::write.table(data.frame(stage = name, error = msg),
                     stage_errors_path, sep = ",", row.names = FALSE,
                     col.names = first, append = !first, qmethod = "double")
}

run_stage <- function(name, fn) {
  if (!(name %in% enabled_names)) return(invisible(NULL))
  stage_idx <<- stage_idx + 1L
  pct <- round(100 * (stage_idx - 1) / total_stages)
  pipeline_log(cfg, sprintf("[%d/%d %3d%%] %s — start",
                            stage_idx, total_stages, pct, name))
  # Drop this stage's outputs from earlier runs BEFORE anything else (also
  # before the upstream-skip below), so whatever is on disk afterwards was
  # written by this run. See R/utils_stage_outputs.R.
  clear_stage_outputs(cfg, name)
  up <- upstream_failed(name, names(stage_errors))
  if (length(up) > 0) {
    pipeline_log(cfg, sprintf("upstream stage %s failed — skipping %s",
                              paste(up, collapse = ", "), name))
    record_stage_error(name, simpleError(sprintf(
      "skipped: upstream %s failed", paste(up, collapse = ", "))))
    return(invisible(NULL))
  }
  t0 <- Sys.time()
  if (name %in% .FATAL_STAGES) {
    measured <- measure_stage(fn)
  } else {
    measured <- tryCatch(measure_stage(fn), error = function(e) {
      record_stage_error(name, e)
      NULL
    })
    if (is.null(measured)) return(invisible(NULL))
  }
  elapsed  <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  stage_times[[name]] <<- elapsed
  stage_mem[[name]]   <<- measured$mem_mb
  pipeline_log(cfg, sprintf("[%d/%d %3d%%] %s — done in %s, peak %.0f MB",
                            stage_idx, total_stages, pct, name,
                            fmt_duration(elapsed), measured$mem_mb))
  measured$value
}

inputs  <- run_stage("load_inputs", function() load_inputs(cfg))
cleaned <- run_stage("clean_data",  function() clean_data(inputs, cfg))

if (!is.null(cleaned)) {
  run_stage("normalisation",          function() normalise_data(cleaned, cfg))
  run_stage("taxonomy",               function() run_taxonomy(cleaned, cfg))
  run_stage("shared_fraction",        function() run_shared_fraction(cleaned, cfg))
  run_stage("taxa_tree",              function() run_taxa_tree(cleaned, cfg))
  run_stage("relative_abundance",     function() run_relative_abundance(cleaned, cfg))
  run_stage("alpha_diversity",        function() run_alpha_diversity(cleaned, cfg))
  run_stage("beta_diversity",         function() run_beta_diversity(cleaned, cfg))
  run_stage("differential_abundance", function() run_aldex(cleaned, cfg))
  run_stage("daa_tree",               function() run_daa_tree(cleaned, cfg))
  run_stage("resistome",              function() run_resistome(cleaned, cfg))
  run_stage("virulome",               function() run_virulome(cleaned, cfg))
  run_stage("mobilome",               function() run_mobilome(cleaned, cfg))
  run_stage("network",                function() run_network(cleaned, cfg))
}

# Fails the stage (stage_errors.csv, `strict`) when Quarto fails; see
# render_report() in R/utils_stage_outputs.R.
run_stage("report", function() render_report(cfg, cfg_path, repo_root))

# Publication panels + supplementary tables XLSX. Runs BEFORE manifest so
# the manifest can catalogue the rendered composites (R/13 builds its
# figures_index in-process via build_stages_index() — no manifest.json
# round-trip). Gated by cfg$stages$panels (default TRUE).
run_stage("panels", function() run_panels(cfg))

pipeline_end <- Sys.time()

# Emit manifest.json after panels so its build_stage_panels() entry lists
# the actual TIFF/PNG/PDF files that were just written. Gated by
# cfg$stages$manifest (default TRUE); consults stage_times to mark each
# stage complete / skipped / failed.
run_stage("manifest", function() {
  write_manifest(
    cfg,
    stage_times        = stage_times,
    pipeline_start     = pipeline_start,
    pipeline_end       = pipeline_end,
    pipeline_repo_root = repo_root
  )
})

total_elapsed <- as.numeric(difftime(Sys.time(), pipeline_start, units = "secs"))
pipeline_log(cfg, sprintf("Pipeline finished — %d/%d stages complete in %s",
                          stage_idx - length(stage_errors), total_stages, fmt_duration(total_elapsed)))

# Per-stage breakdown, sorted slowest -> fastest, with a Total footer.
# Helps spot bottlenecks without scrolling the run log line by line. The
# peak-MB column reports the R-process peak across the stage (max across
# stages, not sum, in the Total footer — stages run sequentially so peak
# is the relevant aggregate).
if (length(stage_times) > 0) {
  st_secs <- unlist(stage_times)
  st_mem  <- vapply(names(st_secs),
                    function(n) stage_mem[[n]] %||% NA_real_,
                    numeric(1))
  ord     <- order(st_secs, decreasing = TRUE)
  pct     <- 100 * st_secs / total_elapsed
  width   <- max(nchar(c(names(st_secs), "Total")))
  lines   <- sprintf("  %-*s  %8s  %5.1f%%  %7.0f MB",
                     width, names(st_secs)[ord],
                     vapply(st_secs[ord], fmt_duration, character(1)),
                     pct[ord], st_mem[ord])
  divider <- paste0("  ", strrep("-", width + 2 + 8 + 2 + 6 + 2 + 10))
  total   <- sprintf("  %-*s  %8s  %5.1f%%  %7.0f MB",
                     width, "Total",
                     fmt_duration(total_elapsed), 100.0,
                     max(st_mem, na.rm = TRUE))
  pipeline_log(cfg, paste0("Stage breakdown (slowest first):\n",
                           paste(c(lines, divider, total), collapse = "\n")))
}

if (length(stage_errors) > 0) {
  pipeline_log(cfg, sprintf(
    "WARNING: %d stage(s) failed: %s (details: %s)",
    length(stage_errors), paste(names(stage_errors), collapse = ", "),
    stage_errors_path
  ))
  if (isTRUE(cfg$stages$strict)) quit(save = "no", status = 1)
}
