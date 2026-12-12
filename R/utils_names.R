# utils_names.R — group levels used as file names, keys and separators.
#
# A group level is any string (an age band "70+", "A/B", "≥65", " x "). It is
# never parsed back out of a joined string: code keys on level indices, and
# level text only goes into labels and CSV cells. File names come from
# name_slugs(), which makes them unique and filesystem-safe, and every stage
# that writes per-level / per-pair files also writes a small index
# (<datasets>/<stage>/file_index.csv: kind, label, slug, file) so the report
# and the composite panels map a file back to its level without reading the
# level out of the file name.

# Slugs reserved for a stage's own files: a level called "overall" must not
# overwrite chord_overall.png / sankey_overall.*.
NAME_SLUG_RESERVED <- "overall"

# Unique, filesystem-safe slugs for a vector of labels, in label order.
#   - runs of characters outside [A-Za-z0-9] (plus `keep`, e.g. "_-") become "_"
#   - a slug that would be empty gets "x"
#   - a slug already taken (compared case-insensitively, as Windows and macOS
#     file systems do) or reserved gets "_2", "_3" ... appended, in label order
#   - identical labels share one slug; the result is deterministic
name_slugs <- function(x, reserved = NAME_SLUG_RESERVED, keep = "") {
  x <- as.character(x)
  u <- unique(x)
  base <- gsub(sprintf("[^A-Za-z0-9%s]+", keep), "_", u)
  base[is.na(u) | !nzchar(base)] <- "x"
  taken <- tolower(reserved)
  out <- character(length(u))
  for (i in seq_along(u)) {
    s <- base[i]; k <- 1L
    while (tolower(s) %in% taken) { k <- k + 1L; s <- paste0(base[i], "_", k) }
    taken <- c(taken, tolower(s)); out[i] <- s
  }
  out[match(x, u)]
}

# Named slug vector (names = levels) for the levels of a grouping variable.
# Byte-order sort (method = "radix"), not the locale's: which level keeps the
# plain slug on a collision must not depend on the OS (Windows and Linux
# collate "-" and "_" differently).
level_slugs <- function(levels, keep = "_-") {
  lv <- sort(unique(as.character(levels[!is.na(levels)])), method = "radix")
  stats::setNames(name_slugs(lv, keep = keep), lv)
}

# ---- file index ---------------------------------------------------------------

file_index_path <- function(dir) file.path(dir, "file_index.csv")

# Add rows (kind, label, slug, file) to <dir>/file_index.csv, replacing any
# earlier rows of the same kind(s) so a re-run never leaves stale entries.
file_index_write <- function(dir, rows) {
  rows <- as.data.frame(rows, stringsAsFactors = FALSE)
  path <- file_index_path(dir)
  old <- file_index_read(dir)
  if (!is.null(old)) old <- old[!old$kind %in% rows$kind, , drop = FALSE]
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(rbind(old, rows[c("kind", "label", "slug", "file")]), path)
  invisible(path)
}

file_index_read <- function(dir) {
  path <- file_index_path(dir)
  if (!file.exists(path)) return(NULL)
  tryCatch(
    as.data.frame(readr::read_csv(path, show_col_types = FALSE,
                                  col_types = readr::cols(.default = readr::col_character()),
                                  na = character())),
    error = function(e) NULL)
}

# Label for a file of `kind`: index first, else the file stem with `prefix`
# removed (older runs written before the index existed).
file_index_label <- function(index, kind, file, prefix = "") {
  if (!is.null(index)) {
    i <- index[index$kind == kind & index$file == basename(file), , drop = FALSE]
    if (nrow(i) > 0) return(i$label[[1]])
  }
  sub(paste0("^", prefix), "", tools::file_path_sans_ext(basename(file)))
}

# Slug of a level for files of `kind`: index first, else name_slugs() over the
# stage's levels.
file_index_slug <- function(index, kind, level, all_levels = level, keep = "_-") {
  if (!is.null(index)) {
    i <- index[index$kind == kind & index$label == level, , drop = FALSE]
    if (nrow(i) > 0) return(i$slug[[1]])
  }
  level_slugs(all_levels, keep)[[level]]
}

# ---- config / metadata check ---------------------------------------------------

# Group levels of every configured grouping column. Any text is a valid level
# (the pipeline keys on level indices, not on text); only an empty or blank
# value is unusable, because it cannot be told apart from missing and has no
# printable label.
validate_group_levels <- function(meta, cfg) {
  for (col in unlist(cfg$metadata$group_cols)) {
    if (!col %in% colnames(meta)) next
    v <- as.character(meta[[col]])
    blank <- !is.na(v) & !nzchar(trimws(v))
    if (any(blank)) {
      stop(sprintf(paste0("metadata column '%s' (metadata.group_cols) has %d empty or blank value(s) ",
                          "(rows %s); give every sample a level or leave the cell missing (NA)"),
                   col, sum(blank), paste(utils::head(which(blank), 5), collapse = ", ")))
    }
  }
  invisible(TRUE)
}

# Make display labels unique (identical text for different keys): later
# duplicates get " #2", " #3" ... Order-stable; unique input is unchanged.
unique_labels <- function(x) {
  x <- as.character(x)
  n <- stats::ave(seq_along(x), x, FUN = seq_along)
  ifelse(n == 1L, x, paste0(x, " #", n))
}
