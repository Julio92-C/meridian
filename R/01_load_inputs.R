# 01_load_inputs.R — read raw Kraken2/Bracken/ABRicate/Re-centrifuge reports
# and the study metadata. Returns a named list; downstream modules read from it.

load_inputs <- function(cfg) {
  pipeline_log(cfg, "Loading inputs")

  abricate <- readr::read_csv(
    file.path(cfg$project_root, cfg$inputs$abricate_summary),
    show_col_types = FALSE
  )

  kraken2 <- readr::read_delim(
    file.path(cfg$project_root, cfg$inputs$kraken2_report),
    delim = "\t", escape_double = FALSE, trim_ws = TRUE,
    show_col_types = FALSE
  )

  # Bracken is optional: no inputs.bracken_report -> NULL (gene stages that
  # need it are skipped). A report that is configured but cannot be read is an
  # error, not a silent skip.
  bracken <- NULL
  if (!is.null(cfg$inputs$bracken_report) && nzchar(cfg$inputs$bracken_report)) {
    brk_path <- file.path(cfg$project_root, cfg$inputs$bracken_report)
    bracken <- tryCatch(
      readr::read_csv(brk_path, show_col_types = FALSE),
      error = function(e) stop(sprintf("inputs.bracken_report could not be read (%s): %s",
                                       brk_path, conditionMessage(e)), call. = FALSE)
    )
  }

  # Re-centrifuge path may be a glob, but it must match exactly one file:
  # which of several files would be read is not something to leave to sort order.
  rcf_pattern <- file.path(cfg$project_root, cfg$inputs$recentrifuge_csv)
  rcf_files   <- Sys.glob(rcf_pattern)
  if (length(rcf_files) == 0)
    stop(sprintf("inputs.recentrifuge_csv matched no file: %s", rcf_pattern), call. = FALSE)
  if (length(rcf_files) > 1)
    stop(sprintf("inputs.recentrifuge_csv matched %d files (%s); point it at one file",
                 length(rcf_files), paste(basename(rcf_files), collapse = ", ")), call. = FALSE)
  # Re-centrifuge CSVs are wide (~350 cols) with mixed-type preamble rows
  # (cnt/una/sco labels, ID rows) before the numeric counts begin. readr's
  # vroom backend has segfaulted on this shape — use data.table::fread with
  # everything coerced to character (R/02 casts back to numeric after the
  # rank-aware column slicing).
  recentrifuge <- data.table::fread(
    rcf_files[[1]],
    header     = TRUE,
    colClasses = "character",
    data.table = FALSE
  )

  metadata <- read_metadata(cfg)
  # Group levels may be any text (see R/utils_names.R); only blanks are rejected.
  validate_group_levels(metadata, cfg)

  taxid_fixes <- NULL
  if (!is.null(cfg$taxid_fixes_file)) {
    fix_path <- file.path(cfg$project_root, cfg$taxid_fixes_file)
    if (file.exists(fix_path)) {
      taxid_fixes <- readr::read_csv(fix_path, show_col_types = FALSE)
    }
  }

  list(
    abricate     = abricate,
    kraken2      = kraken2,
    bracken      = bracken,
    recentrifuge = recentrifuge,
    metadata     = metadata,
    taxid_fixes  = taxid_fixes
  )
}
