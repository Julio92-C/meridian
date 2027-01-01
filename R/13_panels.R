# 13_panels.R — assemble publication-ready multi-panel figures + a
# supplementary tables XLSX workbook from the per-stage PNGs the pipeline
# emits plus the kind-tagged manifest. Driven by templates/frontiers_v2_slots.yaml
# (Frontiers v2 layout) by default; override via cfg$panels$slots_yaml.
#
# Outputs (under <project>/<figures_dir>/panels/):
#   main/fig01_<slug>.png    ... fig10_<slug>.png    — 10 main figures
#   supplementary/figS01_<slug>.png ... figS17_<slug>.png — 17 supplementary
#
# Outputs (under <project>/<datasets_dir>/panels/):
#   supplementary_tables.xlsx — multi-tab workbook with one tab per
#   `table_entry` kind in the manifest, plus an Index sheet.

# ---------------------------------------------------------------------------
# Public entry point
# ---------------------------------------------------------------------------

# Genetic-element alpha panels (resistome / virulome / mobilome richness and
# Shannon) are drawn by R/09-R/11 with p_adj adjusted within each module,
# because the other modules have not run yet. With
# stats.ge_alpha_padj_scope: cross_domain, the composites instead show p_adj
# adjusted per metric across the three modules (the ge_alpha_kw accumulator,
# as reported in summary tables), so figures and tables agree.
.panels_ge_alpha_padj <- function(plot_obj, abs_path, cfg) {
  if (!identical(cfg$stats$ge_alpha_padj_scope, "cross_domain")) return(plot_obj)
  m <- regmatches(abs_path, regexec(
    "(resistome|virulome|mobilome)[/\\\\]alpha_(richness|shannon)_(violin|bar)\\.png$",
    abs_path, ignore.case = TRUE))[[1]]
  if (length(m) == 0) return(plot_obj)
  summ <- tryCatch(padj_summary_finalise(cfg, "ge_alpha_kw"), error = function(e) NULL)
  if (is.null(summ)) return(plot_obj)
  row <- summ[tolower(summ$key) == tolower(m[2]) & summ$family == tolower(m[3]), , drop = FALSE]
  if (nrow(row) != 1) return(plot_obj)
  relabel <- function(x) sub("p_adj \\(([^)]+)\\) = [^ )|]+",
                             sprintf("p_adj (\\1) = %.2g", row$p_adj), x)
  for (i in seq_along(plot_obj$layers)) {
    ly <- plot_obj$layers[[i]]
    if (is.character(ly$aes_params$label)) ly$aes_params$label <- relabel(ly$aes_params$label)
    if (is.data.frame(ly$data) && is.character(ly$data$label)) ly$data$label <- relabel(ly$data$label)
  }
  for (f in c("title", "subtitle")) {
    if (is.character(plot_obj$labels[[f]])) plot_obj$labels[[f]] <- relabel(plot_obj$labels[[f]])
  }
  plot_obj
}

run_panels <- function(cfg) {
  pipeline_log(cfg, "Publication panels + supplementary tables")
  pcfg <- cfg$panels %||% list()
  if (isFALSE(pcfg$enabled %||% TRUE)) {
    pipeline_log(cfg, "Panels stage disabled — skipping")
    return(invisible(NULL))
  }

  # Default slot layout ships in templates/; override via cfg$panels$slots_yaml.
  default_yaml <- file.path(.panels_repo_root(), "templates",
                             "frontiers_v2_slots.yaml")
  yaml_path <- pcfg$slots_yaml %||% default_yaml
  if (!file.exists(yaml_path)) {
    pipeline_log(cfg, sprintf(
      "Panels: slot YAML not found at %s — skipping", yaml_path
    ))
    return(invisible(NULL))
  }

  # Panels runs BEFORE manifest in the current pipeline ordering (so the
  # manifest can catalogue what was actually rendered). Instead of round-
  # tripping through manifest.json, ask the per-stage builders in R/14 for
  # the same in-memory dict via build_stages_index(). Empty stage_times is
  # fine — panels only needs figures[] / tables[], not status/duration_s.
  slots         <- yaml::read_yaml(yaml_path)
  # Per-project additive overrides on top of the shared slot layout — lets
  # one project tweak a specific slot (canvas size, composite text) without
  # forking the whole YAML or affecting other projects that read the same
  # default file. modifyList recurses into nested lists, so a slot_overrides
  # block only needs the keys actually being changed.
  if (!is.null(pcfg$slot_overrides)) {
    slots <- modifyList(slots, pcfg$slot_overrides)
  }
  stages_index  <- .panels_stages_index(cfg)
  manifest_like <- list(stages = stages_index)
  # Stages that failed in this run may still have older PNG/CSV files on disk
  # from a previous run. Drop their entries so slots/tables treat them as
  # missing instead of assembling stale artifacts (files are left untouched).
  failed_stages <- read_stage_errors(cfg)$stage
  if (length(failed_stages) > 0) {
    pipeline_log(cfg, sprintf(
      "Panels: ignoring outputs of failed stage(s): %s",
      paste(failed_stages, collapse = ", ")))
    manifest_like$stages <- manifest_like$stages[
      !(names(manifest_like$stages) %in% failed_stages)]
  }
  figures_index <- .panels_index_figures(manifest_like)
  tables_index  <- .panels_index_tables(manifest_like)

  fig_root <- file.path(cfg$project_root, cfg$outputs$figures_dir, "panels")
  dir.create(file.path(fig_root, "main"),          recursive = TRUE,
             showWarnings = FALSE)
  dir.create(file.path(fig_root, "supplementary"), recursive = TRUE,
             showWarnings = FALSE)

  # Wipe any stale panel PNGs from previous runs / previous YAML versions
  # so the directory only ever reflects the current slot layout. Without
  # this, renaming a slot or moving one between main/supplementary leaves
  # an orphaned file behind.
  for (sub in c("main", "supplementary")) {
    stale <- list.files(file.path(fig_root, sub),
                         pattern = "\\.(png|pdf|tiff?)$", full.names = TRUE)
    if (length(stale) > 0) file.remove(stale)
  }

  built_main <- character()
  for (slug in names(slots$main %||% list())) {
    out_path <- file.path(fig_root, "main", paste0(slug, ".png"))
    built <- .panels_build_slot(slug, slots$main[[slug]], figures_index,
                                cfg, out_path)
    if (!is.null(built)) built_main <- c(built_main, built)
  }
  built_supp <- character()
  for (slug in names(slots$supplementary %||% list())) {
    out_path <- file.path(fig_root, "supplementary", paste0(slug, ".png"))
    built <- .panels_build_slot(slug, slots$supplementary[[slug]],
                                 figures_index, cfg, out_path)
    if (!is.null(built)) built_supp <- c(built_supp, built)
  }
  pipeline_log(cfg, sprintf(
    "Panels: %d/%d main + %d/%d supplementary slots assembled",
    length(built_main), length(slots$main %||% list()),
    length(built_supp), length(slots$supplementary %||% list())
  ))

  # ---- Supplementary tables XLSX -----------------------------------------
  ds_root <- file.path(cfg$project_root, cfg$outputs$datasets_dir, "panels")
  dir.create(ds_root, recursive = TRUE, showWarnings = FALSE)
  xlsx_path <- file.path(ds_root, "supplementary_tables.xlsx")
  .panels_build_supplementary_xlsx(tables_index, cfg, xlsx_path)

  invisible(list(
    main_panels          = built_main,
    supplementary_panels = built_supp,
    supplementary_xlsx   = xlsx_path
  ))
}

# ---------------------------------------------------------------------------
# Stages index for the panels stage (#18). Cross-module summaries are
# finalised first: stats/ge_alpha_kw_padj_summary.csv is otherwise written
# only by the manifest stage, which runs after panels, so a fresh run's
# supplementary workbook had no sheet for it. Finalising is idempotent (it
# rewrites the summary from the run's accumulator), so the manifest stage's
# own call still gives the same file.
# ---------------------------------------------------------------------------

.panels_stages_index <- function(cfg) {
  tryCatch(padj_summary_finalise(cfg, "ge_alpha_kw"), error = function(e) {
    pipeline_log(cfg, sprintf("Panels: ge_alpha_kw summary not finalised: %s",
                              conditionMessage(e)))
  })
  build_stages_index(cfg, repo_root = .panels_repo_root())
}

# ---------------------------------------------------------------------------
# Repo-root discovery (same trick as run_pipeline.R / smoketest scripts).
# ---------------------------------------------------------------------------

.panels_repo_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) == 1) {
    script_dir <- normalizePath(dirname(sub("^--file=", "", file_arg[1])))
    # Entry can be the repo-root run_pipeline.R OR a one-level-deep script
    # in R/ or scripts/. Probe for templates/ next to the script first; if
    # not there, walk up one level.
    if (dir.exists(file.path(script_dir, "templates"))) return(script_dir)
    return(normalizePath(dirname(script_dir)))
  }
  normalizePath(getwd())
}

# ---------------------------------------------------------------------------
# Composite theme override
# ---------------------------------------------------------------------------

# Applied to every ggplot we re-render natively from .rds. Per-stage plots
# are tuned for standalone viewing (12pt base text, full-size legend); in
# a composite cell those defaults overlap with neighbours. This override
# shrinks text + legend, drops the per-plot title (the composite uses
# A/B/C tags instead), and adds a small plot margin.
#
# Knobs (all optional, sensible defaults):
#   cfg$panels$composite_base_size    (default 9)   base text pt
#   cfg$panels$composite_legend_size  (default 7)   legend text pt
#   cfg$panels$composite_margin_pt    (default 6)   plot margin pt on all sides
#   cfg$panels$composite_unified      (default FALSE) when TRUE, force axis.text =
#                                                    axis.title = base and legend.title =
#                                                    legend.text (no ±1pt offsets), so every
#                                                    glyph in a ggplot panel renders at one of
#                                                    just two sizes (base / legend).
#   cfg$panels$strip_plot_title       (default TRUE) drop per-plot title
.panels_composite_theme <- function(cfg) {
  base <- cfg$panels$composite_base_size   %||% 9
  legd <- cfg$panels$composite_legend_size %||% 7
  marg <- cfg$panels$composite_margin_pt   %||% 6
  unified <- isTRUE(cfg$panels$composite_unified %||% FALSE)
  strip_title <- isTRUE(cfg$panels$strip_plot_title %||% TRUE)
  axis_text_size  <- if (unified) base else max(6, base - 1)
  legend_title_sz <- if (unified) legd else legd + 1
  th <- ggplot2::theme(
    text           = ggplot2::element_text(size = base),
    axis.text      = ggplot2::element_text(size = axis_text_size),
    axis.title     = ggplot2::element_text(size = base),
    strip.text     = ggplot2::element_text(size = base),
    plot.tag       = ggplot2::element_text(size = base),
    legend.text    = ggplot2::element_text(size = legd),
    legend.title   = ggplot2::element_text(size = legend_title_sz),
    legend.key.size  = grid::unit(0.4, "cm"),
    legend.spacing   = grid::unit(0.15, "cm"),
    legend.box.margin = ggplot2::margin(0, 0, 0, 0),
    plot.margin    = ggplot2::margin(marg, marg, marg, marg, "pt")
  )
  # Optional legend padding: cfg$panels$legend_box_margin_pt = [t, r, b, l]
  # (space around the whole legend block) and cfg$panels$legend_box_spacing_pt
  # (gap between plot area and legend; ggplot default ~11pt).
  lbm <- unlist(cfg$panels$legend_box_margin_pt)
  if (length(lbm) == 4) {
    th <- th + ggplot2::theme(legend.box.margin =
      ggplot2::margin(lbm[1], lbm[2], lbm[3], lbm[4], "pt"))
  }
  # Uniform legend rows: a key height >= the tallest label (superscript
  # footnote letters make some labels taller than the 0.4 cm key, which
  # spreads those rows apart) plus a fixed gap between rows.
  if (!is.null(cfg$panels$legend_key_height_cm)) {
    th <- th + ggplot2::theme(legend.key.height =
      grid::unit(cfg$panels$legend_key_height_cm, "cm"))
  }
  if (!is.null(cfg$panels$legend_key_spacing_y_pt)) {
    th <- th + ggplot2::theme(legend.key.spacing.y =
      grid::unit(cfg$panels$legend_key_spacing_y_pt, "pt"))
  }
  if (!is.null(cfg$panels$legend_box_spacing_pt)) {
    th <- th + ggplot2::theme(legend.box.spacing =
      grid::unit(cfg$panels$legend_box_spacing_pt, "pt"))
  }
  if (strip_title) {
    th <- th + ggplot2::theme(
      plot.title    = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank()
    )
  }
  th
}

# Resize / re-space ggrepel text labels (e.g. the prevalence-vs-TPM
# panels) at composite scale. Their size is a layer parameter, so the
# composite theme can't reach it.
#
# Knobs (all optional; nothing changes when none is set):
#   cfg$panels$repel_label_size      pt size of repel labels
#   cfg$panels$repel_box_padding     lines of padding around each label
#   cfg$panels$repel_point_padding   lines kept clear around each point
#   cfg$panels$repel_force           ggrepel repulsion strength
#   cfg$panels$repel_y_headroom      extra top expansion (fraction of range)
#       so labels on the highest points have free space to move into
#   cfg$panels$repel_avoid_all_points  TRUE -> labels also steer clear of
#       UNLABELLED points (ggrepel only avoids points present in the label
#       layer's own data, so the top-N subset otherwise gets drawn over by
#       its unlabelled neighbours). Implemented with the documented ggrepel
#       trick: feed every point, blank label "" for the unlabelled ones.
.panels_tune_repel <- function(plot_obj, cfg) {
  pc <- cfg$panels
  if (is.null(pc$repel_label_size) && is.null(pc$repel_box_padding) &&
      is.null(pc$repel_point_padding) && is.null(pc$repel_force) &&
      is.null(pc$repel_y_headroom) && !isTRUE(pc$repel_avoid_all_points)) {
    return(plot_obj)
  }
  for (i in seq_along(plot_obj$layers)) {
    ly <- plot_obj$layers[[i]]
    if (!inherits(ly$geom, c("GeomTextRepel", "GeomLabelRepel"))) next
    new_ly <- tryCatch({
      # Mutates the layer in place: plot_obj is a fresh readRDS() copy, so
      # nothing on disk changes. (Don't ggproto(NULL, ly)-copy here: ggproto
      # re-evaluates the parent symbol lazily and would self-reference.)
      if (!is.null(pc$repel_label_size)) {
        ly$aes_params$size <- pc$repel_label_size / ggplot2::.pt
      }
      if (!is.null(pc$repel_box_padding)) {
        ly$geom_params$box.padding <- grid::unit(pc$repel_box_padding, "lines")
      }
      if (!is.null(pc$repel_point_padding)) {
        ly$geom_params$point.padding <- grid::unit(pc$repel_point_padding,
                                                   "lines")
      }
      if (!is.null(pc$repel_force)) ly$geom_params$force <- pc$repel_force
      if (isTRUE(pc$repel_avoid_all_points) && is.data.frame(ly$data) &&
          is.data.frame(plot_obj$data) && !is.null(ly$mapping$label)) {
        full     <- plot_obj$data
        lab_top  <- rlang::eval_tidy(ly$mapping$label, data = ly$data)
        lab_full <- rlang::eval_tidy(ly$mapping$label, data = full)
        full$.repel_lab <- ifelse(lab_full %in% lab_top,
                                  as.character(lab_full), "")
        ly$data <- full
        ly$mapping[["label"]] <- rlang::quo(.data[[".repel_lab"]])
      }
      ly
    }, error = function(e) {
      pipeline_log(cfg, sprintf("Panels: repel tuning skipped (%s)",
                                conditionMessage(e)))
      NULL
    })
    if (!is.null(new_ly)) plot_obj$layers[[i]] <- new_ly
  }
  has_repel <- any(vapply(plot_obj$layers, function(l)
    inherits(l$geom, c("GeomTextRepel", "GeomLabelRepel")), logical(1)))
  if (has_repel && !is.null(pc$repel_y_headroom)) {
    plot_obj <- suppressMessages(plot_obj + ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.05, pc$repel_y_headroom))))
  }
  plot_obj
}

# ---------------------------------------------------------------------------
# Display-only label shortening with footnote letters
# ---------------------------------------------------------------------------
# Shortens long category names in legends and ggrepel point labels ONLY at
# composite render time — plot data, stats and every dataset on disk keep
# the full names. Each shortened label gets a superscript letter (a, b, c,
# ...) assigned per figure in legend order, and the letter -> short -> full
# key is written to <figures_dir>/panels/label_keys/<slug>.csv so captions
# can point readers to the full names used in heatmaps / tables.
#
# Knobs:
#   cfg$panels$label_renames        named map  full name -> short name
#   cfg$panels$label_shorten_regex  list of {pattern, replacement} (perl);
#                                   applied to names not in label_renames,
#                                   first matching rule wins
#   cfg$panels$label_footnotes      TRUE (default) -> add superscript letters
.panels_label_map <- function(values, cfg) {
  rn <- unlist(cfg$panels$label_renames)
  rx <- cfg$panels$label_shorten_regex
  v  <- unique(as.character(values))
  v  <- v[!is.na(v) & nzchar(v)]
  if (length(v) == 0 || (length(rn) == 0 && length(rx) == 0)) {
    return(character())
  }
  out <- v
  hit <- v %in% names(rn)
  out[hit] <- rn[v[hit]]
  for (r in rx) {
    todo <- out == v
    out[todo] <- sub(r$pattern, r$replacement, v[todo], perl = TRUE)
  }
  dup <- out %in% out[duplicated(out)]      # never merge two categories
  out[dup] <- v[dup]
  ch <- out != v
  stats::setNames(out[ch], v[ch])
}

# Legend breaks of the discrete fill/colour guides of a ggplot, in legend
# order. Empty when the plot has no such legend.
.panels_legend_values <- function(p) {
  out <- character()
  # Hidden legends (legend.position = "none", e.g. the prevalence panels)
  # still report guide data — skip them so only visible keys get letters.
  lp <- tryCatch(p$theme$legend.position, error = function(e) NULL)
  if (identical(lp, "none")) return(out)
  for (aes_nm in c("fill", "colour")) {
    gd <- tryCatch(ggplot2::get_guide_data(p, aes_nm), error = function(e) NULL)
    if (is.data.frame(gd) && ".label" %in% names(gd)) {
      out <- c(out, as.character(gd$.label))
    }
  }
  out
}

.panels_repel_values <- function(p) {
  out <- character()
  for (ly in p$layers) {
    if (!inherits(ly$geom, c("GeomTextRepel", "GeomLabelRepel"))) next
    if (is.data.frame(ly$data) && ".repel_lab" %in% names(ly$data)) {
      out <- c(out, ly$data$.repel_lab)
    } else if (!is.null(ly$mapping$label)) {
      d <- if (is.data.frame(ly$data)) ly$data else p$data
      out <- c(out, as.character(tryCatch(
        rlang::eval_tidy(ly$mapping$label, data = d),
        error = function(e) character())))
    }
  }
  out
}

# plotmath-safe string: "text" or "text"^"a"
.panels_pm <- function(txt, letter = NA_character_) {
  q <- paste0('"', gsub('(["\\\\])', '\\\\\\1', txt), '"')
  letter <- rep_len(letter, length(q))
  ifelse(is.na(letter), q, paste0(q, '^"', letter, '"'))
}

.panels_apply_label_key <- function(p, key) {
  # key: data.frame(full, short, letter)
  fmt <- function(x) {
    x <- as.character(x)
    i <- match(x, key$full)
    shown <- ifelse(is.na(i), x, key$short[i])
    .panels_pm(shown, if (all(is.na(key$letter))) NA_character_
                      else key$letter[i])
  }
  # Legends: relabel existing discrete fill/colour scales (keeps palettes)
  for (sc in p$scales$scales) {
    if (length(intersect(sc$aesthetics, c("fill", "colour"))) == 0) next
    if (!inherits(sc, "ScaleDiscrete")) next
    sc$labels <- function(breaks) parse(text = fmt(breaks))
  }
  # ggrepel point labels
  for (ly in p$layers) {
    if (!inherits(ly$geom, c("GeomTextRepel", "GeomLabelRepel"))) next
    d <- if (is.data.frame(ly$data)) ly$data else p$data
    labs <- if (".repel_lab" %in% names(d)) d$.repel_lab else
      as.character(rlang::eval_tidy(ly$mapping$label, data = d))
    blank <- is.na(labs) | labs == ""
    d$.repel_lab <- ifelse(blank, "", fmt(labs))
    # With parse = TRUE ggrepel no longer recognises "" as "no label" and
    # draws a leader line for every unlabelled point; hide those per row
    # via the segment.alpha aesthetic (points are still repelled from).
    d$.repel_seg_a <- ifelse(blank, 0, 1)
    ly$data <- d
    ly$mapping[["label"]] <- rlang::quo(.data[[".repel_lab"]])
    ly$mapping[["segment.alpha"]] <- rlang::quo(.data[[".repel_seg_a"]])
    ly$geom_params$parse <- TRUE
  }
  p
}

# Slot-level driver: one lettering per figure, legend order first, then any
# names that only appear as point labels.
.panels_shorten_labels <- function(plots, native, slug, cfg) {
  if (is.null(cfg$panels$label_renames) &&
      is.null(cfg$panels$label_shorten_regex)) return(plots)
  res <- tryCatch({
    idx  <- which(native)
    vals <- unlist(lapply(plots[idx], .panels_legend_values))
    vals <- c(vals, unlist(lapply(plots[idx], .panels_repel_values)))
    vals <- unique(vals[!is.na(vals) & nzchar(vals)])
    m <- .panels_label_map(vals, cfg)
    if (length(m) == 0) return(plots)
    full <- vals[vals %in% names(m)]
    use_fn <- isTRUE(cfg$panels$label_footnotes %||% TRUE)
    key <- data.frame(
      letter = if (use_fn) letters[seq_along(full)] else NA_character_,
      short  = unname(m[full]),
      full   = full,
      stringsAsFactors = FALSE
    )
    for (i in idx) plots[[i]] <- .panels_apply_label_key(plots[[i]], key)
    key_dir <- file.path(cfg$project_root, cfg$outputs$figures_dir,
                         "panels", "label_keys")
    dir.create(key_dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(key, file.path(key_dir, paste0(slug, ".csv")),
                     row.names = FALSE)
    pipeline_log(cfg, sprintf("Panels[%s]: %d label(s) shortened -> %s",
                              slug, nrow(key), paste0("label_keys/", slug,
                                                      ".csv")))
    plots
  }, error = function(e) {
    pipeline_log(cfg, sprintf("Panels[%s]: label shortening skipped (%s)",
                              slug, conditionMessage(e)))
    NULL
  })
  res %||% plots
}

# Rename the raw grouping-column label (e.g. "type") wherever it shows up as
# an axis or legend title, to a publication-friendly name.
#
# Knob: cfg$panels$group_label (default NULL = leave labels untouched).
# Matches only titles that are exactly cfg$metadata$group_cols[[1]], so
# custom titles set at the stage level ("Drug class", "Plasmid replicon")
# are never clobbered. ggplot2::get_labs() resolves the mapping-derived
# defaults (x = type, fill = type, colour = type) that ggplot2 >= 3.5.2 no
# longer stores in plot$labels.
.panels_relabel_group <- function(plot_obj, cfg) {
  new_lab <- cfg$panels$group_label
  grp     <- cfg$metadata$group_cols[[1]]
  if (is.null(new_lab) || !nzchar(new_lab) || is.null(grp)) return(plot_obj)
  cur <- tryCatch(ggplot2::get_labs(plot_obj), error = function(e) NULL)
  if (is.null(cur)) return(plot_obj)
  hits <- names(cur)[vapply(cur, function(v) {
    is.character(v) && length(v) == 1L && identical(v, grp)
  }, logical(1))]
  hits <- hits[nzchar(hits)]
  if (length(hits) == 0) return(plot_obj)
  plot_obj + do.call(ggplot2::labs,
                     stats::setNames(as.list(rep(new_lab, length(hits))),
                                     hits))
}

# ---------------------------------------------------------------------------
# Per-slot / per-panel composite overrides (from the slots YAML)
# ---------------------------------------------------------------------------

# Recognised keys in a slot's `composite:` block (or a panel's `composite:`
# block). Panel-level beats slot-level when both are set.
#
#   legend_position : "right" | "left" | "top" | "bottom" | "none"
#   legend_ncol     : integer  (forces guide_legend ncol)
#   legend_nrow     : integer  (forces guide_legend nrow)
#   legend_title    : false    (drops the legend title, e.g. a wide top legend)
#   axis_text_size  : numeric  pt size override for axis.text
#   strip_axis_text : "x" | "y" | "both" | "none"   (drop labels entirely)
#
# Anything not present is left untouched so the global theme override and
# the .rds's own theme apply.

.panels_merge_composite <- function(slot_block, panel_block) {
  base <- if (is.null(slot_block)) list() else slot_block
  over <- if (is.null(panel_block)) list() else panel_block
  modifyList(base, over)
}

.panels_apply_overrides <- function(plot_obj, overrides) {
  if (length(overrides) == 0) return(plot_obj)

  th <- list()
  if (!is.null(overrides$legend_position)) {
    th$legend.position <- overrides$legend_position
  }
  if (!is.null(overrides$legend_text_size)) {
    th$legend.text  <- ggplot2::element_text(
      size = as.numeric(overrides$legend_text_size)
    )
    th$legend.title <- ggplot2::element_text(
      size = as.numeric(overrides$legend_text_size) + 1
    )
  }
  if (isFALSE(overrides$legend_title)) {
    th$legend.title <- ggplot2::element_blank()
  }
  if (!is.null(overrides$legend_key_size_cm)) {
    th$legend.key.size <- grid::unit(
      as.numeric(overrides$legend_key_size_cm), "cm"
    )
  }
  if (!is.null(overrides$axis_text_size)) {
    th$axis.text <- ggplot2::element_text(
      size = as.numeric(overrides$axis_text_size)
    )
  }
  if (!is.null(overrides$strip_axis_text)) {
    s <- tolower(overrides$strip_axis_text)
    if (s %in% c("x", "both", "all")) {
      th$axis.text.x <- ggplot2::element_blank()
    }
    if (s %in% c("y", "both", "all")) {
      th$axis.text.y <- ggplot2::element_blank()
    }
    # "all" also blanks axis titles + ticks — needed for ggraph-based
    # panels (fig09 network) where theme_void() in the source gets
    # overwritten by the composite axis.title default and the layout
    # x/y coords end up bleeding into the panel.
    if (s == "all") {
      th$axis.title  <- ggplot2::element_blank()
      th$axis.ticks  <- ggplot2::element_blank()
    }
  }
  if (length(th) > 0) {
    plot_obj <- plot_obj + do.call(ggplot2::theme, th)
  }

  if (!is.null(overrides$legend_ncol) || !is.null(overrides$legend_nrow)) {
    plot_obj <- plot_obj + ggplot2::guides(
      fill   = ggplot2::guide_legend(ncol = overrides$legend_ncol,
                                       nrow = overrides$legend_nrow),
      colour = ggplot2::guide_legend(ncol = overrides$legend_ncol,
                                       nrow = overrides$legend_nrow)
    )
  }
  plot_obj
}

# ---------------------------------------------------------------------------
# `per_group: true` slot expansion
# ---------------------------------------------------------------------------

# Expand any panel spec carrying `per_group: true` into one entry per level
# of cfg$metadata$group_cols[[1]] (controls excluded — sourced from
# cfg_group_levels() in R/14_manifest.R). Each expanded entry inherits the
# original kind / domain / composite block and gets a `group:` filter equal
# to the file slug of the level. The slug is looked up in the network stage's
# <datasets>/network/file_index.csv (level -> file, written by
# R/12_network.R with name_slugs(), unique per level), so it matches the
# figures_index `group` field (derived from the filename by R/14); with no
# index (older run) the same helper is applied to the configured levels.
#
# If no levels are resolvable (missing metadata, empty group column), the
# `per_group` entry is dropped silently — the slot's `required` semantics
# then drive whether the whole slot skips or partially renders.
.panels_expand_per_group <- function(panels, cfg, slug, sec_id) {
  out <- list()
  expanded <- 0L
  for (p in panels) {
    if (isTRUE(p$per_group %||% FALSE)) {
      levels <- tryCatch(cfg_group_levels(cfg), error = function(e) character(0))
      if (length(levels) == 0) {
        pipeline_log(cfg, sprintf(
          "Panels[%s/%s]: per_group spec has no resolvable levels — dropped",
          slug, sec_id
        ))
        next
      }
      p$per_group <- NULL
      p$tag       <- NULL  # let the resolver auto-assign LETTERS in order
      net_index <- file_index_read(file.path(cfg$project_root, cfg$outputs$datasets_dir, "network"))
      idx_kind  <- if (identical(p$kind, "sankey")) "sankey" else "chord"
      for (lvl in levels) {
        slot_p       <- p
        slot_p$group <- file_index_slug(net_index, idx_kind, lvl, levels)
        out[[length(out) + 1]] <- slot_p
      }
      expanded <- expanded + length(levels)
    } else {
      out[[length(out) + 1]] <- p
    }
  }
  if (expanded > 0) {
    pipeline_log(cfg, sprintf(
      "Panels[%s/%s]: per_group expanded to %d panel(s)",
      slug, sec_id, expanded
    ))
  }
  out
}

# ---------------------------------------------------------------------------
# Manifest indexing
# ---------------------------------------------------------------------------

# Flatten every stage.figures entry into a single list, preserving the
# `kind`, `path`, and any filterable metadata (domain/metric/pair/...) the
# pipeline tagged it with.
.panels_index_figures <- function(manifest) {
  out <- list()
  stages <- manifest$stages %||% list()
  for (stage_name in names(stages)) {
    figs <- stages[[stage_name]]$figures %||% list()
    for (f in figs) {
      f$stage <- stage_name
      out[[length(out) + 1]] <- f
    }
  }
  out
}

.panels_index_tables <- function(manifest) {
  out <- list()
  stages <- manifest$stages %||% list()
  for (stage_name in names(stages)) {
    tbls <- stages[[stage_name]]$tables %||% list()
    for (t in tbls) {
      t$stage <- stage_name
      out[[length(out) + 1]] <- t
    }
  }
  out
}

# ---------------------------------------------------------------------------
# Slot composition
# ---------------------------------------------------------------------------

.panels_build_slot <- function(slug, spec, figures_index, cfg, out_path) {
  if (!requireNamespace("cowplot", quietly = TRUE) ||
      !requireNamespace("magick",  quietly = TRUE)) {
    pipeline_log(cfg, sprintf(
      "Panels[%s]: cowplot/magick not available — skipping", slug
    ))
    return(NULL)
  }

  use_labels <- !identical(spec$labels, FALSE)

  # Two layout modes:
  # 1. Flat (legacy)  — spec$panels + spec$rows + spec$cols. Single grid.
  # 2. Sections (new) — spec$sections is a list of {panels, rows, cols,
  #    rel_height} groups stacked vertically. Used when one panel needs
  #    to span the full row width above a sub-grid (e.g. the diet-effects
  #    supplementaries: A on top, B-E in 2x2 below).
  if (!is.null(spec$sections) && length(spec$sections) > 0) {
    section_blocks <- list()
    section_rel    <- numeric()
    section_rows   <- integer()
    total_cols     <- 1L
    total_panels   <- 0L
    for (i in seq_along(spec$sections)) {
      sec    <- spec$sections[[i]]
      block  <- .panels_build_section_grid(slug, sec, figures_index, cfg,
                                            use_labels, sprintf("sec%d", i))
      if (is.null(block)) return(NULL)
      section_blocks[[length(section_blocks) + 1]] <- block$grid
      section_rel <- c(section_rel,
                       as.numeric(sec$rel_height %||% block$rows))
      section_rows <- c(section_rows, block$rows)
      total_cols   <- max(total_cols, as.integer(block$cols))
      total_panels <- total_panels + block$n_panels
    }
    composed <- cowplot::plot_grid(
      plotlist     = section_blocks,
      ncol         = 1,
      rel_heights  = section_rel
    )
    # Sum the *actual* row counts across sections so the output canvas
    # gets enough vertical room (rel_height is a relative split within
    # the canvas, NOT a row-count substitute). For 1+2x2 layout this
    # gives rows_eq = 3, matching the legacy 3x2 layout footprint.
    rows_eq <- sum(section_rows)
    cols    <- total_cols
    n_panels_for_log <- total_panels
  } else {
    block <- .panels_build_section_grid(slug, spec, figures_index, cfg,
                                         use_labels, "main")
    if (is.null(block)) return(NULL)
    composed         <- block$grid
    rows_eq          <- block$rows
    cols             <- block$cols
    n_panels_for_log <- block$n_panels
  }

  # Slot title is opt-in (default off). Journal figures get a caption,
  # not a baked-in italic title; including one steals canvas height and
  # clashes with the panel labels (A/B/C/...). Re-enable via
  # cfg$panels$show_title = TRUE.
  if (isTRUE(cfg$panels$show_title %||% FALSE)) {
    title <- spec$title %||% slug
    composed_final <- cowplot::plot_grid(
      cowplot::ggdraw() + cowplot::draw_label(title, fontface = "italic",
                                                size = 13),
      composed,
      ncol = 1,
      rel_heights = c(0.05, 0.95)
    )
  } else {
    composed_final <- composed
  }

  dpi    <- cfg$panels$dpi    %||% 300
  # width_in/height_in on the slot itself (set via cfg$panels$slot_overrides)
  # beats the project-wide cfg$panels$width/height, which in turn beats the
  # cols/rows formula sized for typical multi-panel composites. Dense
  # single-panel slots (a 46-row heatmap, a 50-entry legend) need more
  # canvas than that formula gives a 1x1 grid.
  width  <- spec$width_in  %||% cfg$panels$width  %||% (5.5 * cols)
  height <- spec$height_in %||% cfg$panels$height %||% (4.5 * rows_eq + 0.4)

  # Output format toggles. PNG is the default container (and the path returned
  # to the caller / logged); TIFF + PDF are optional siblings. Disable PNG via
  # cfg$panels$png = FALSE when you only need a publication TIFF.
  emit_png  <- isTRUE(cfg$panels$png  %||% TRUE)
  emit_tiff <- isTRUE(cfg$panels$tiff %||% FALSE)
  emit_pdf  <- isTRUE(cfg$panels$pdf  %||% FALSE)
  if (!emit_png && !emit_tiff && !emit_pdf) emit_png <- TRUE  # safety net

  if (emit_png) {
    ggplot2::ggsave(out_path, composed_final,
                     width = width, height = height,
                     dpi = dpi, bg = "white", limitsize = FALSE)
  }

  if (emit_tiff) {
    tiff_path <- sub("\\.png$", ".tiff", out_path)
    ggplot2::ggsave(tiff_path, composed_final,
                     width = width, height = height,
                     dpi = dpi, bg = "white", limitsize = FALSE,
                     device = grDevices::tiff,
                     compression = "lzw")
  }

  if (emit_pdf) {
    pdf_path <- sub("\\.png$", ".pdf", out_path)
    ggplot2::ggsave(pdf_path, composed_final,
                     width = width, height = height, limitsize = FALSE,
                     device = grDevices::cairo_pdf)
  }

  pipeline_log(cfg, sprintf(
    "Panels[%s]: %d panel(s) assembled -> %s",
    slug, n_panels_for_log, basename(out_path)
  ))
  out_path
}

# Build a single panel grid from a `panels` spec block. Used by both the
# legacy flat layout and the new section-based layout. Returns a list of
# (grid, rows, cols, n_panels) on success, NULL on failure / empty.
.panels_build_section_grid <- function(slug, sec_spec, figures_index, cfg,
                                        use_labels, sec_id) {
  panels <- sec_spec$panels %||% list()
  if (length(panels) == 0) return(NULL)

  # Expand any `per_group: true` spec into one panel per primary-grouping
  # level. Lets a slot like figS_chord_by_treatment adapt from
  # chicken_batch1's 3 treatments (Dulce / Reference_diet / Soyabean_meal)
  # to lung_microbiome's 2 (Exhale / Sputum) without hardcoded group names.
  panels <- .panels_expand_per_group(panels, cfg, slug, sec_id)

  resolved <- vector("list", length(panels))
  missing_required <- character()
  for (i in seq_along(panels)) {
    p <- panels[[i]]
    hit <- .panels_find_match(p, figures_index, cfg)
    if (is.null(hit)) {
      if (isFALSE(p$required %||% TRUE)) {
        resolved[[i]] <- NULL
      } else {
        missing_required <- c(
          missing_required,
          sprintf("%s (kind=%s)", p$tag %||% LETTERS[i], p$kind)
        )
      }
    } else {
      resolved[[i]] <- list(panel = p, entry = hit)
    }
  }
  if (length(missing_required) > 0) {
    pipeline_log(cfg, sprintf(
      "Panels[%s/%s]: missing required panels %s — slot skipped",
      slug, sec_id, paste(missing_required, collapse = ", ")
    ))
    return(NULL)
  }
  resolved <- Filter(Negate(is.null), resolved)
  if (length(resolved) == 0) {
    pipeline_log(cfg, sprintf(
      "Panels[%s/%s]: no usable panels — section skipped", slug, sec_id
    ))
    return(NULL)
  }

  plots <- list()
  tags  <- character()
  native <- logical()
  n_native <- 0L
  n_raster <- 0L
  for (item in resolved) {
    abs_path <- .panels_resolve_path(cfg, item$entry$path)
    if (!file.exists(abs_path)) {
      pipeline_log(cfg, sprintf(
        "Panels[%s/%s]: PNG missing on disk (%s) — slot skipped",
        slug, sec_id, abs_path
      ))
      return(NULL)
    }
    # Prefer a sibling .rds containing the original ggplot object so we can
    # re-render at the composite canvas resolution. Fall back to reading the
    # PNG via magick when no .rds is available (non-ggplot outputs like
    # pheatmap / circlize / UpSet are still raster).
    rds_path <- sub("\\.(png|pdf)$", ".rds", abs_path,
                    ignore.case = TRUE)
    plot_obj <- NULL
    if (rds_path != abs_path && file.exists(rds_path)) {
      plot_obj <- tryCatch(readRDS(rds_path), error = function(e) NULL)
      if (is.null(plot_obj) || !inherits(plot_obj, "ggplot")) {
        plot_obj <- NULL  # fall through to raster
      }
    }
    n_raster_before <- n_raster
    if (is.null(plot_obj)) {
      img <- tryCatch(magick::image_read(abs_path), error = function(e) NULL)
      if (is.null(img)) {
        pipeline_log(cfg, sprintf(
          "Panels[%s/%s]: failed to read %s — slot skipped",
          slug, sec_id, abs_path
        ))
        return(NULL)
      }
      plot_obj <- cowplot::ggdraw() + cowplot::draw_image(img)
      n_raster <- n_raster + 1L
    } else {
      # Apply the composite theme override so per-stage plots tuned for
      # standalone viewing (12pt text, big legend) shrink to fit cleanly
      # at composite scale.
      plot_obj <- plot_obj + .panels_composite_theme(cfg)
      plot_obj <- .panels_relabel_group(plot_obj, cfg)
      plot_obj <- .panels_tune_repel(plot_obj, cfg)
      plot_obj <- .panels_ge_alpha_padj(plot_obj, abs_path, cfg)
      # Per-slot or per-panel composite overrides from the slots YAML
      # (e.g. legend_position: right, legend_ncol: 2). Slot-level applies
      # to every panel in the slot; panel-level wins when both are set.
      overrides <- .panels_merge_composite(sec_spec$composite,
                                            item$panel$composite)
      plot_obj <- .panels_apply_overrides(plot_obj, overrides)
      n_native <- n_native + 1L
    }
    plots[[length(plots) + 1]] <- plot_obj
    native <- c(native, identical(n_raster_before, n_raster))
    tags <- c(tags, item$panel$tag %||% LETTERS[length(plots)])
  }
  plots <- .panels_shorten_labels(plots, native, slug, cfg)
  if (n_native + n_raster > 0) {
    pipeline_log(cfg, sprintf(
      "Panels[%s/%s]: %d native (.rds) + %d raster (.png)",
      slug, sec_id, n_native, n_raster
    ))
  }

  rows <- max(1L, as.integer(sec_spec$rows %||% 1L))
  cols <- max(1L, as.integer(sec_spec$cols %||% length(plots)))
  if (rows * cols < length(plots)) {
    rows <- ceiling(length(plots) / cols)
  }

  grid <- cowplot::plot_grid(
    plotlist       = plots,
    labels         = if (use_labels) tags else NULL,
    label_size     = 16,
    label_fontface = "bold",
    nrow           = rows,
    ncol           = cols
  )
  list(grid = grid, rows = rows, cols = cols, n_panels = length(plots))
}

# ---------------------------------------------------------------------------
# Slot panel spec → manifest entry
# ---------------------------------------------------------------------------

# Resolve the `composition_main` kind: the R/05 figure named by
# relative_abundance.main_panel (default "group" -> relative_abundance_group,
# "stream" -> relative_abundance_stream, "sample" -> relative_abundance). When
# that figure is not in the manifest or not on disk (e.g. the per-sample
# figure was skipped), fall back to the next available one in the order
# group -> stream -> sample and log it. The chosen PNG's sibling .rds is then
# picked up by the usual native-ggplot path in .panels_build_section_grid().
.panels_composition_main <- function(figures_index, cfg) {
  hits <- list()
  for (entry in figures_index) {
    if (!identical(entry$stage, "relative_abundance")) next
    stem <- tools::file_path_sans_ext(basename(entry$path %||% ""))
    k <- names(RA_MAIN_PANEL_FILES)[match(stem, RA_MAIN_PANEL_FILES)]
    if (is.na(k) || !is.null(hits[[k]])) next
    if (file.exists(.panels_resolve_path(cfg, entry$path))) hits[[k]] <- entry
  }
  wanted <- ra_main_panel_wanted(cfg)
  pick   <- ra_main_panel_source(cfg, names(hits))
  if (is.null(pick)) return(NULL)
  if (!identical(pick, wanted)) {
    pipeline_log(cfg, sprintf(
      "Panels: relative_abundance.main_panel '%s' not available — using '%s' for the relative-abundance panel",
      wanted, pick))
  }
  hits[[pick]]
}

# Filter the figures index by every field present on the panel spec (kind,
# domain, metric, pair, organism, rank). First match wins.
.panels_find_match <- function(panel_spec, figures_index, cfg) {
  # `composition_main`: the fig05 relative-abundance slot. The figure is chosen
  # by relative_abundance.main_panel (group | stream | sample), not by a fixed
  # manifest kind, so it can follow the project config.
  if (identical(panel_spec$kind, "composition_main")) {
    return(.panels_composition_main(figures_index, cfg))
  }
  filters <- panel_spec[setdiff(names(panel_spec),
                                 c("tag", "required", "composite"))]
  if (is.null(filters$kind)) return(NULL)
  for (entry in figures_index) {
    match <- TRUE
    for (f in names(filters)) {
      want <- filters[[f]]
      have <- entry[[f]]
      if (is.null(have)) { match <- FALSE; break }
      if (f == "pair") {
        # pair is a 2-element list; compare as set so order doesn't matter
        if (length(want) != length(have) ||
            !all(sort(unlist(want)) == sort(unlist(have)))) {
          match <- FALSE; break
        }
      } else if (length(want) > 1) {
        if (length(have) != length(want) ||
            !all(unlist(want) == unlist(have))) {
          match <- FALSE; break
        }
      } else {
        if (as.character(want) != as.character(have)) {
          match <- FALSE; break
        }
      }
    }
    if (match) return(entry)
  }
  NULL
}

# Resolve a manifest-relative path back to an absolute path on disk. The
# pipeline writes paths as `<datasets_dir>/...` or `<figures_dir>/...`
# under project_root; manifest stores them as relative-from-project-root.
.panels_resolve_path <- function(cfg, rel_path) {
  if (file.exists(rel_path)) return(normalizePath(rel_path, mustWork = FALSE))
  candidate <- file.path(cfg$project_root, rel_path)
  if (file.exists(candidate)) return(normalizePath(candidate, mustWork = FALSE))
  candidate
}

# ---------------------------------------------------------------------------
# Supplementary tables XLSX
# ---------------------------------------------------------------------------

# Reads every (table_entry kind, csv path) pair the manifest exposes,
# builds a multi-tab workbook with one tab per kind. Sheet names are
# truncated + sanitised (Excel cap = 31 chars, no /\?*[]: characters).
# Adds an Index sheet listing (kind, sheet, description, n_rows, source).
.panels_build_supplementary_xlsx <- function(tables_index, cfg, out_path) {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    pipeline_log(cfg,
      "Panels XLSX: openxlsx not available — skipping supplementary_tables.xlsx")
    return(invisible(NULL))
  }
  if (length(tables_index) == 0) {
    pipeline_log(cfg, "Panels XLSX: no table entries in manifest — skipping")
    return(invisible(NULL))
  }

  wb <- openxlsx::createWorkbook()
  index_rows <- list()
  used_sheet_names <- character()

  for (t in tables_index) {
    abs_csv <- .panels_resolve_path(cfg, t$path %||% "")
    if (!file.exists(abs_csv)) next
    df <- tryCatch(
      readr::read_csv(abs_csv, show_col_types = FALSE, progress = FALSE),
      error = function(e) NULL
    )
    if (is.null(df) || nrow(df) == 0) next

    sheet <- .panels_safe_sheet_name(t$kind %||% basename(abs_csv),
                                       used_sheet_names)
    used_sheet_names <- c(used_sheet_names, sheet)

    openxlsx::addWorksheet(wb, sheet)
    openxlsx::writeData(wb, sheet, df, headerStyle = openxlsx::createStyle(
      textDecoration = "bold", fgFill = "#E8EEF7"
    ))
    openxlsx::freezePane(wb, sheet, firstRow = TRUE)
    openxlsx::setColWidths(wb, sheet,
                            cols = seq_len(ncol(df)), widths = "auto")

    index_rows[[length(index_rows) + 1]] <- data.frame(
      kind         = t$kind %||% NA_character_,
      sheet        = sheet,
      description  = t$description %||% NA_character_,
      n_rows       = nrow(df),
      source_path  = t$path %||% NA_character_,
      stringsAsFactors = FALSE
    )
  }

  if (length(index_rows) == 0) {
    pipeline_log(cfg, "Panels XLSX: no readable tables found — skipping")
    return(invisible(NULL))
  }

  index_df <- do.call(rbind, index_rows)
  openxlsx::addWorksheet(wb, "Index")
  openxlsx::worksheetOrder(wb) <- c(length(used_sheet_names) + 1L,
                                     seq_len(length(used_sheet_names)))
  openxlsx::writeData(wb, "Index", index_df,
                      headerStyle = openxlsx::createStyle(
                        textDecoration = "bold", fgFill = "#D9E2F3"
                      ))
  openxlsx::freezePane(wb, "Index", firstRow = TRUE)
  openxlsx::setColWidths(wb, "Index", cols = seq_len(ncol(index_df)),
                          widths = "auto")

  openxlsx::saveWorkbook(wb, out_path, overwrite = TRUE)
  pipeline_log(cfg, sprintf(
    "Panels XLSX: %d tables -> %s", nrow(index_df), basename(out_path)
  ))
  invisible(out_path)
}

.panels_safe_sheet_name <- function(raw, used) {
  s <- gsub("[\\\\/\\?\\*\\[\\]:]", "_", as.character(raw))
  if (nchar(s) > 31) s <- substr(s, 1, 31)
  # Deduplicate against already-used names (Excel sheet names are unique).
  base <- s
  i <- 2L
  while (s %in% used) {
    suffix <- sprintf("_%d", i)
    s <- paste0(substr(base, 1, 31 - nchar(suffix)), suffix)
    i <- i + 1L
  }
  s
}
